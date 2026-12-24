"""Host analyses and the bounded worker thread that runs them.

A host analysis runs in Python on the host, on copies of the fields the plan
hands it.  The worker holds every host analysis and its carry, and processes
``submit``-ted items in order on one daemon thread.  A full queue makes the
caller wait; nothing is ever dropped.  A worker exception is kept and re-raised
in the caller's thread by ``raise_pending``; after it the worker stops
processing but keeps consuming the queue, so ``submit`` and ``drain`` never
deadlock.
"""
import queue
import re
import threading

from climt.io.analysis import Analysis


def _snake(name):
    return re.sub(r"(?<!^)(?=[A-Z])", "_", name).lower()


class HostAnalysis(Analysis):
    """``init(specs) -> carry``; ``update(carry, fields, time) -> carry``;
    ``emit(carry, time) -> (dict of arrays | DataFrame | None, carry)``.

    A DataFrame becomes a parquet part.  A dict of arrays becomes one emit of
    a zarr group, and every array needs its dimensions and units:

    - an array named as one of the analysis's inputs, with that input's shape
      (after the filters), takes that input's spec;
    - any other array must have an ``ArraySpec`` in ``output_specs(specs)``
      (``specs``: the input specs after the filters, as ``init`` gets them).

    An array with neither raises ``ValueError`` at the cut.

    With a ``Mean`` in ``filters``, ``update`` is called once per window, with
    the window's mean; ``time`` is the window's end.
    """

    on = "host"

    def __init__(self, inputs, *, sample=None, emit, levels=None, name=None, filters=None):
        self.kind = _snake(type(self).__name__)
        super().__init__(inputs, emit, sample=sample, levels=levels, name=name,
                         filters=filters)

    @property
    def inputs(self):
        return self.fields

    def signature(self):
        return (type(self).__qualname__,) + super().signature()[1:]

    def output_specs(self, specs):
        """``{array name: ArraySpec}`` for emitted arrays not named as an input."""
        return {}

    def init(self, specs):
        return None

    def update(self, carry, fields, time):
        return carry

    def emit(self, carry, time):
        return None, carry


_STOP = object()


class HostWorker:
    def __init__(self, store, analyses, specs, maxsize=4, analysis_specs=None):
        """``analysis_specs`` maps an analysis name to the specs that analysis
        sees (its inputs after the filters); others see ``specs``."""
        self.store = store
        self.analyses = dict(analyses)
        self.results = []
        own = analysis_specs or {}
        self._specs = {n: a.output_specs(own.get(n, specs)) for n, a in self.analyses.items()}
        # Specs an emitted array takes when it is named as an input.
        self._input_specs = {n: {f: own.get(n, specs)[f] for f in a.field_names
                                 if f in own.get(n, specs)}
                             for n, a in self.analyses.items()}
        self._carries = {n: a.init(own.get(n, specs)) for n, a in self.analyses.items()}
        self._error = None
        self._closed = False
        self._queue = queue.Queue(maxsize)
        self._thread = threading.Thread(target=self._run, daemon=True,
                                        name="climt-io-host-worker")
        self._thread.start()

    # -- caller side --------------------------------------------------------
    def submit(self, name, kind, payload):
        if kind not in ("samples", "emit"):
            raise ValueError(f"kind must be 'samples' or 'emit', not {kind!r}")
        if self._closed:
            raise RuntimeError("HostWorker is closed")
        if name not in self.analyses:
            raise KeyError(f"HostWorker has no analysis named {name!r}; it has "
                           f"{sorted(self.analyses)}")
        self._queue.put((name, kind, payload))

    def drain(self):
        self._queue.join()

    def raise_pending(self):
        if self._error is not None:
            raise self._error

    def get_carries(self):
        """Carries by analysis name; valid only after ``drain()``."""
        return dict(self._carries)

    def set_carries(self, carries):
        """Replace the carries (restore); valid only after ``drain()``."""
        self._carries.update(carries)

    def close(self):
        if self._closed:
            return
        self.drain()
        self._closed = True
        self._queue.put(_STOP)
        self._thread.join()

    # -- worker side ----------------------------------------------------------
    def _run(self):
        while True:
            item = self._queue.get()
            try:
                if item is _STOP:
                    return
                if self._error is None:
                    try:
                        self._process(*item)
                    # BaseException too (KeyboardInterrupt in a host analysis):
                    # it is kept and re-raised in the caller by raise_pending.
                    except BaseException as exc:  # noqa: BLE001 - re-raised in caller
                        self._error = exc
            finally:
                self._queue.task_done()

    def _process(self, name, kind, payload):
        a = self.analyses[name]
        if kind == "samples":
            carry = self._carries[name]
            for time, fields in payload:
                carry = a.update(carry, fields, time)
            self._carries[name] = carry
            return
        time, bounds = payload
        out, self._carries[name] = a.emit(self._carries[name], time)
        if out is None:
            return
        specs = self._grid_specs(name, out) if isinstance(out, dict) else None
        if self.store is None:
            self.results.append((name, time, bounds, out))
        elif specs is not None:
            coords = a.chain.coords()
            used = {d for s in specs.values() for d in s.dims}
            self.store.append_grids(name, time, bounds, out, specs, {},
                                    coords={k: v for k, v in coords.items() if k in used})
        else:
            self.store.append_table(name, out, time=time)

    def _grid_specs(self, name, out):
        """The spec of every array in a dict emit: ``output_specs``, else the
        input of that name and shape; ``ValueError`` for an array with neither."""
        own, inputs = self._specs[name], self._input_specs[name]
        specs = {}
        for key, value in out.items():
            spec = own.get(key)
            if spec is None and key in inputs:
                shape = tuple(getattr(value, "shape", ()))
                if shape == tuple(inputs[key].shape):
                    spec = inputs[key]
            if spec is None:
                raise ValueError(
                    f"{name}: the emitted array {key!r} (shape "
                    f"{tuple(getattr(value, 'shape', ()))}) is not one of the analysis's "
                    f"inputs with that input's shape, so it needs an ArraySpec (dims and "
                    f"units) from the analysis's output_specs()")
            specs[key] = spec
        return specs
