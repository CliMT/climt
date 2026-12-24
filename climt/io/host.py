"""The bounded worker thread that runs the host steps.

A ``HostStep`` runs in Python on the host, on copies of the fields the plan
hands it.  The worker holds every host step and its carry, and processes
``submit``-ted items in order on one daemon thread.  A full queue makes the
caller wait; nothing is ever dropped.  A worker exception is kept and re-raised
in the caller's thread by ``raise_pending``; after it the worker stops
processing but keeps consuming the queue, so ``submit`` and ``drain`` never
deadlock.
"""
import queue
import threading

_STOP = object()


class HostWorker:
    def __init__(self, store, steps, specs, maxsize=4, coords=None):
        """``steps`` maps an output's name to its host step, ``specs`` to the
        specs of the fields that step receives, and ``coords`` to a function
        from emitted specs to the coordinates of their dimensions."""
        self.store = store
        self.steps = dict(steps)
        self.results = []
        self._coords = coords or {}
        self._inputs = {n: dict(specs[n]) for n in self.steps}
        self._specs = {n: s.output_specs(self._inputs[n]) for n, s in self.steps.items()}
        self._carries = {n: s.init(self._inputs[n]) for n, s in self.steps.items()}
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
        if name not in self.steps:
            raise KeyError(f"HostWorker has no output named {name!r}; it has "
                           f"{sorted(self.steps)}")
        self._queue.put((name, kind, payload))

    def drain(self):
        self._queue.join()

    def raise_pending(self):
        if self._error is not None:
            raise self._error

    def get_carries(self):
        """Carries by output name; valid only after ``drain()``."""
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
                    # BaseException too (KeyboardInterrupt in a host step):
                    # it is kept and re-raised in the caller by raise_pending.
                    except BaseException as exc:  # noqa: BLE001 - re-raised in caller
                        self._error = exc
            finally:
                self._queue.task_done()

    def _process(self, name, kind, payload):
        step = self.steps[name]
        if kind == "samples":
            carry = self._carries[name]
            for time, fields in payload:
                carry = step.update(carry, fields, time)
            self._carries[name] = carry
            return
        time, bounds = payload
        out, self._carries[name] = step.emit(self._carries[name], time)
        if out is None:
            return
        specs = self._grid_specs(name, out) if isinstance(out, dict) else None
        if self.store is None:
            self.results.append((name, time, bounds, out))
        elif specs is not None:
            coords = self._coords[name](specs) if name in self._coords else {}
            self.store.append_grids(name, time, bounds, out, specs, {}, coords=coords)
        else:
            self.store.append_table(name, out, time=time)

    def _grid_specs(self, name, out):
        """The spec of every array in a dict emit: ``output_specs``, else the
        field of that name and shape; ``ValueError`` for an array with neither."""
        own, inputs = self._specs[name], self._inputs[name]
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
                    f"{tuple(getattr(value, 'shape', ()))}) is not one of the output's "
                    f"fields with that field's shape, so it needs an ArraySpec (dims and "
                    f"units) from output_specs() of {type(self.steps[name]).__name__}")
            specs[key] = spec
        return specs
