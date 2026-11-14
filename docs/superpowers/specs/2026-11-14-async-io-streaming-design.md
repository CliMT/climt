# Asynchronous output and live monitoring for climt — design

Date: 2026-11-14. Size: project. Branch: `feature/async-io-streaming`.

## Intent

Today every climt example writes output and draws plots inside the time
loop: `NetCDFMonitor(..., write_on_store=True)` opens and closes a file per
store, and `PlotFunctionMonitor` redraws a matplotlib figure in the
simulation process. A slow disk or a closed window stalls or kills the run,
and the only way to watch a run is an animated notebook, which breaks
easily and cannot be reached from another machine.

The maintainer wants output and visualisation out of the loop: the
simulation hands data to something else and moves on. Storage and
dashboards become separate processes that can be started, stopped and
attached to independently, several at once, and from a remote machine.

## Goals

- A `sympl.Monitor` subclass the loop calls exactly as it calls today's
  monitors (`monitor.store(state)`), which returns after copying and
  sending, without touching disk or a display.
- A storage server that receives every published sample and appends it to a
  zarr store. **Storage is lossless**: if the writer falls behind, the
  simulation buffers a bounded number of samples and then waits.
- Any number of live viewers attached to the same stream. **Viewing is
  lossy**: a slow viewer skips to the newest sample and never slows the
  simulation or the writer. A viewer that joins late fills in history from
  the store.
- Remote monitoring: a run on a cluster can be watched from a laptop.
- The plot functions already written for the examples
  (`plot_function(fig, state)`) work unchanged in a viewer process.
- The unit of publication is a **segment**: one or more time samples of a
  set of fields. A Python loop publishes segments of length one; a
  `jax.lax.scan` chunk publishes its whole stacked output as one segment.

## Non-goals

- Authentication or encryption on the sockets. Endpoints bind to
  `127.0.0.1` by default; remote use goes through an SSH tunnel.
- Publishing faster than about ten segments per second, or MPI-parallel
  output.
- Replaying the stream after a storage-server restart, or de-duplicating
  samples when a run is resumed under the same run id.
- Calendars other than the standard library's (`datetime.datetime`) and
  elapsed time (`datetime.timedelta`). cftime times raise `TypeError`.
- Browser (Pyodide) support. `import climt` must stay free of these
  dependencies.
- Replacing `NetCDFMonitor` or `PlotFunctionMonitor`; they stay.

## Anti-goals

- Silent loss on the storage path. A sample that was not stored must be
  visible: as an exception in the simulation, or as a recorded gap in the
  run's status file.
- Executing anything received from the network. The wire format is JSON
  plus raw array bytes; nothing is ever unpickled.
- A run id from the network reaching the filesystem unchecked.
- A viewer or a malformed message being able to stop the storage server.

## Approaches

1. **Hub: the simulation sends to one storage server, which writes and then
   re-publishes** (chosen). The simulation holds one socket and knows one
   address. The server acknowledges each segment after it is on disk, which
   gives real backpressure and a verifiable "everything was stored" at
   close. Because the server re-publishes only what it has stored, a viewer
   never sees a sample that a late joiner could not find in the store.
   Viewers and the dashboard run next to the store; a remote user tunnels
   the dashboard's HTTP port, the same pattern as Jupyter or TensorBoard.
2. **The simulation binds a PUB socket and everything subscribes, the
   writer included.** Fewer moving parts, but PUB/SUB drops silently for
   slow subscribers, so storage could not be lossless without a second
   channel, and the simulation process would own two sockets and the
   fan-out.
3. **A background writer thread inside the simulation process.** No second
   process to start, but it shares the GIL and the process's fate with the
   model, cannot be watched remotely, and does nothing for multiple
   viewers.

## Architecture

```
simulation process                storage server                 viewers
------------------                --------------                 -------
StreamPublisher --DEALER/ROUTER--> StreamServer --PUB/SUB--> StreamSubscriber
  .store(state)     segment          | append to RunStore        (tail, plot
  .publish_segment  <-- ack ---      | then ack, then publish     viewer,
                                     v                            dashboard)
                              <root>/<run_id>.zarr          late join: read
                              <root>/<run_id>.summary.zarr  <root> directly
                              <root>/<run_id>.json
```

Transport is ZeroMQ (pyzmq is already a dependency of the Jupyter stack).

### Segment and wire format

A segment carries: `run_id`, `session` (a random hex id per publisher
instance), `seq` (0-based per session), `time_kind` (`"datetime"` or
`"timedelta"`), `time_origin` (ISO 8601 of the segment's first time for
`datetime`; empty for `timedelta`), `times` (seconds from `time_origin`, or
total elapsed seconds for `timedelta`), `wall_time`, and fields. Each field
has a name, spatial dimension names, a units string, and an array of shape
`(n_times, *spatial_shape)`.

On the wire a segment is a multipart message: the magic frame
`CLIMTSEG1`, a UTF-8 JSON header, then one frame of C-ordered raw bytes per
field in header order. Only boolean, integer and float arrays are carried;
other state entries (strings such as `area_type`) are skipped by
`store(state)`. An acknowledgement is two frames: `CLIMTACK1` and a JSON
object with `run_id`, `session`, `seq`, `status` (`"ok"` or `"error"`) and
`message`.

`run_id` must match `^[A-Za-z0-9][A-Za-z0-9._-]{0,63}$`. The decoder checks
the magic, the frame count, every field's byte length against its declared
dtype and shape, the leading dimension against the number of times, and the
run id, and raises `SegmentFormatError` otherwise.

### Publisher (lossless side)

`StreamPublisher` connects a DEALER socket to the server. `store(state)`
copies the selected numeric fields (the loop mutates state in place), sends
one segment and returns. It counts published, acknowledged and dropped
segments. When `max_pending` segments are unacknowledged it waits for
acknowledgements up to `stall_timeout` seconds. On timeout the policy
`on_stall` decides: `"raise"` (default) raises `StreamStalledError`;
`"drop"` warns once, counts the segment as dropped, and from then on drops
immediately until acknowledgements resume. An error acknowledgement raises
`StreamRejectedError` on the next call. `close()` waits for every
outstanding acknowledgement, so a normal exit means everything was stored.
`publish_segment(times, arrays, dims, units)` takes stacked arrays directly
and is the path for `lax.scan` output; it accepts anything `numpy.asarray`
accepts.

### Storage server

`StreamServer` binds a ROUTER socket (ingest) and a PUB socket (fan-out),
and owns a `RunStore`. For each message: decode; append to the store;
acknowledge; publish the same frames under the topic `run_id + NUL`. A
message that fails to decode, or that the store rejects, gets an error
acknowledgement and is not published; the server keeps running.

### Run store

One run is three siblings under the root directory:

- `<run_id>.zarr`: an xarray-written dataset, one variable per field with a
  leading `time` dimension. `time` is float64 seconds with CF attributes
  (`units = "seconds since <origin>"`, `calendar = "proleptic_gregorian"`)
  for `datetime` runs and `units = "s"` for elapsed-time runs. The origin
  is the first time ever stored for the run; later segments, including ones
  from a new session with a different origin, are converted to it.
- `<run_id>.summary.zarr`: per field and time, four statistics along a
  `stat` dimension — `mean`, `min`, `max` over finite values (unweighted),
  and `nonfinite`, the count of NaN or infinite values. The statistic
  names are kept in a dataset attribute, not a string coordinate, so the
  store is portable across zarr formats. This is what makes
  late-join history cheap: a dashboard reads summaries, never full fields.
- `<run_id>.json`: the status file, replaced atomically after each append.
  It is the commit point: it records `n_times`, and readers ignore anything
  beyond it. It also records the time kind and origin, each field's dims,
  units, shape and dtype, the last sequence number per session, every
  sequence gap (`missing`), the last model time and the last wall time.

A segment whose field names, spatial shapes, dims, dtypes or units differ
from the run's first segment is rejected with `StoreSchemaError`.

### Viewers (lossy side)

`StreamSubscriber` connects a SUB socket with a small receive buffer.
`poll()` returns the newest segment available and discards older queued
ones, counting them. Three viewers are built on it:

- `tail`: one status line per segment, for terminals and logs.
- The plot viewer: runs an existing `plot_function(fig, state)` in its own
  process, rebuilding a state dictionary of `sympl.DataArray` from each
  segment. This is the drop-in replacement for `PlotFunctionMonitor`.
- The dashboard: a Panel application. For a chosen field it shows the
  domain-mean time series (history from the summary store, then live) and
  the latest frame, drawn according to its rank after dropping size-one
  dimensions: a number, a profile, or an image (fields of rank three or
  more are averaged over their last dimension until two remain, and the
  plot says so). A status line shows run id, model time, samples stored,
  seconds since the last sample, non-finite count and any gaps.

### Entry points

`python -m climt.io serve|tail|runs|plot|dashboard`, and
`climt.io.monitor_session(root, dashboard=False, ...)`, a context manager
that starts a server (and optionally the dashboard) as child processes on
free local ports, yields a session object holding a connected publisher,
the endpoints and the dashboard URL, and on exit flushes and stops them. The second is the one-line path for notebooks and teaching.

## Constraints

- Lives in `climt/io/`. `import climt` must not import `climt.io`, zmq,
  zarr, panel, holoviews or matplotlib.
- `import climt.io` needs only pyzmq; zarr and xarray are imported when a
  store is used; panel, holoviews and matplotlib only by their viewers.
- New optional extras in `setup.py`: `stream` (pyzmq, zarr) and `dashboard`
  (pyzmq, zarr, panel, holoviews, bokeh).
- Must work with zarr-python 2 and 3 (Python 3.10 resolves to 2, 3.11+ to
  3); all zarr access goes through xarray with `consolidated=False`.
- Works with both state containers: `sympl.DataArray` and climt's
  `UnytStateContainer`.

## Left to the builder

Dashboard layout and styling; the chunk length along `time` (bounded so a
chunk stays near 4 MB and scalars do not produce one file per sample); the
exact text of `tail` lines beyond the fields named in the plan; how the
dashboard shares one model between browser sessions.
