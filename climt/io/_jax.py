"""The JAX side of an ``OutputPlan``: one jitted stretch kernel shared by
``JaxColumnModel`` and ``JaxGCM``.

A stretch (the steps between two cuts) is one ``lax.scan``.  Each step calls the
model's ``_step``, then ``plan.device_step`` (each time step of each output gated
by ``lax.cond`` on the period before it), then writes what each host step
receives into a buffer preallocated for the stretch.  The stretch's emits are computed at the
end, inside the same jitted function, so the only arrays a ``run`` copies to the
host are the emitted ones and the host buffers; the state and the carries stay
on the device.

Imported only by the builders' plan branches, so ``import climt`` stays free of
``climt.io`` and of JAX.
"""
from datetime import timedelta

import jax
import jax.numpy as jnp
import numpy as np
from jax import lax

from climt.io.output import when

__all__ = ("make_stretch_kernel", "run_plan", "run_with_plan", "plan_run_function",
           "ensemble_plan_run_function")


def make_stretch_kernel(step_fn, plan, n_steps, host_samples, static_fields, emits=()):
    """A jitted ``f(state, params, model_carry, plan_carries, step_index0)
    -> (state, model_carry, plan_carries, host_buffers, emitted)``.

    ``step_fn(state, params, carry) -> (state, carry)`` is one model step;
    ``step_index0`` the model's step index before the stretch (a traced int, so
    one compiled kernel serves every stretch of the same shape).  ``plan`` must
    be bound.  ``host_samples`` maps an output with a host step to the number of
    samples that step receives in the stretch; ``host_buffers[name][field]`` has
    that many rows, in step order.
    ``emitted`` is ``plan.device_emit`` for the outputs in ``emits`` (static).
    ``static_fields`` (numpy, not traced) are merged under the state into the
    fields every output sees.
    """
    hosts = tuple(a for a in plan.host if host_samples.get(a.name, 0) > 0)
    emits = tuple(emits)

    def fields_of(state):
        return {**static_fields, **state}

    def kernel(state, params, model_carry, carries, step_index0):
        fields0 = fields_of(state)
        buffers = {}
        for a in hosts:
            shapes = jax.eval_shape(lambda a=a: plan.host_values(a, fields0, jnp, carries))
            buffers[a.name] = {n: jnp.zeros((host_samples[a.name],) + s.shape, s.dtype)
                               for n, s in shapes.items()}
        counts = {a.name: jnp.zeros((), jnp.int32) for a in hosts}

        def body(c, i):
            state, model_carry, carries, buffers, counts = c
            state, model_carry = step_fn(state, params, model_carry)
            step_index = step_index0 + i + 1
            fields = fields_of(state)
            carries = plan.device_step(carries, fields, step_index, jnp)
            buffers, counts = dict(buffers), dict(counts)
            for a in hosts:
                def write(bc, a=a, carries=carries):
                    buf, k = bc
                    values = plan.host_values(a, fields, jnp, carries)
                    return ({n: lax.dynamic_update_index_in_dim(buf[n], values[n], k, 0)
                             for n in buf}, k + 1)

                buffers[a.name], counts[a.name] = when(
                    plan.is_sample_step(a, step_index), write,
                    (buffers[a.name], counts[a.name]))
            return (state, model_carry, carries, buffers, counts), None

        (state, model_carry, carries, buffers, _), _ = lax.scan(
            body, (state, model_carry, carries, buffers, counts),
            jnp.arange(n_steps))
        emitted, carries = plan.device_emit(carries, fields_of(state), emits, jnp)
        return state, model_carry, carries, buffers, emitted

    return jax.jit(kernel)


def _statics(model):
    return {**model.static_fields, **model._static_raw}


def bind_plan(model, plan):
    """Bind ``plan`` to a JAX model (restoring the model if the plan resumes);
    returns the static fields the kernels close over."""
    statics = _statics(model)
    plan.bind({**model.static_specs, **model.specs}, model.time, model._timestep,
              model.step_index, jnp, fields={**statics, **model.state}, model=model)
    return statics


def _kernel(model, plan, stretch, statics):
    """The compiled kernel for this stretch's shape, cached on the model.

    The key is the stretch shape and the plan's signature, plus the gates
    (period and offset), which the kernel bakes in as constants, and the plan
    itself (the kernel closes over it: a resumed run's new plan compiles
    its own kernels once).  The cached kernel keeps the plan alive, so its id
    is not reused while the entry exists; ``model.clear_plan_cache()`` drops
    every entry."""
    key = (id(plan), stretch.n_steps, tuple(sorted(stretch.host_samples.items())),
           stretch.emits, plan.signature(), tuple(sorted(plan.gates.items())))
    cache = model._plan_kernels
    if key not in cache:
        cache[key] = make_stretch_kernel(model._step, plan, stretch.n_steps,
                                         stretch.host_samples, statics, emits=stretch.emits)
    return cache[key]


def _host_samples(plan, buffers, start_time, step_index, n_steps, timestep):
    """Host buffers as ``{name: [(time, {field: array}), ...]}``, the samples
    ``plan.at_cut`` hands to the worker (writable numpy copies)."""
    out = {}
    for a in plan.host:
        if a.name not in buffers:
            continue
        arrays = {n: np.array(v) for n, v in buffers[a.name].items()}
        steps = [i for i in range(step_index + 1, step_index + n_steps + 1)
                 if plan.is_sample_step(a, i)]
        rows = {len(v) for v in arrays.values()}
        assert rows <= {len(steps)}, (a.name, rows, len(steps))
        out[a.name] = [(start_time + (i - step_index) * timestep,
                        {n: v[j] for n, v in arrays.items()})
                       for j, i in enumerate(steps)]
    return out


def run_plan(model, plan, n_steps, params):
    """``model.run(n_steps, params, outputs=plan)`` for a JAX builder: one kernel
    call per stretch, then ``plan.at_cut``.  The model's state, carry, time and
    step index advance as in a list-output run."""
    from climt._core.jax_support import require_x64

    require_x64(*jax.tree_util.tree_leaves((model.state, params, model._carry)))
    statics = bind_plan(model, plan)
    with plan.running(model):
        for stretch in plan.stretches(model.time, model.step_index, n_steps):
            kernel = _kernel(model, plan, stretch, statics)
            start_time, start_index = model.time, model.step_index
            state, carry, plan.carries, buffers, emitted = kernel(
                model.state, params, model._carry, plan.carries, jnp.asarray(start_index))
            model.state, model._carry = state, carry
            model.step_index = start_index + stretch.n_steps
            model.time = start_time + stretch.n_steps * model._timestep
            samples = _host_samples(plan, buffers, start_time, start_index, stretch.n_steps,
                                    model._timestep)
            plan.at_cut(stretch, emitted, samples, model)


def run_with_plan(model, plan, n_steps, params, output_every):
    """The plan branch of ``JaxColumnModel.run`` and ``JaxGCM.run``: refuse
    ``output_every``, validate the params (the model's own when None), run."""
    from climt._core.column_model_jax import _refuse_output_every, validate_params

    _refuse_output_every(output_every)
    use_params = model.params if params is None else params
    validate_params(use_params, model._expected_params)
    run_plan(model, plan, n_steps, use_params)


def plan_run_function(model, plan, n_steps):
    """``model.run_function(n_steps, plan)``: a pure ``f(state, params, carry=None)
    -> (state, carry, emitted)``.

    ``carry = {"model": model carry, "outputs": the plan's carries}``; None gives
    the initial carry of both.  ``emitted = {name: {var: array}}`` stacks, along a
    new first axis, every emit of the outputs that emit in the run;
    ``f.emit_times`` gives their times.  The plan is bound at the model's
    current time and step index, which fix the stretches and the sample grid;
    the function does not advance the model or the plan, so give each
    ``run_function`` a plan of its own.  ``carry=None`` starts the model carry
    at step 0, so it is refused (``ValueError``) on a model whose step index is
    not 0: pass ``{"model": model carry, "outputs": plan.device_init(jnp)}``
    with the model carry that goes with the model's step index.
    """
    from climt._core.column_model_jax import validate_params
    from climt._core.jax_support import require_x64

    _require_pure(plan, "run_function")
    statics = bind_plan(model, plan)
    step0 = model.step_index
    run, emit_times = _run_stretches(
        model, plan, plan.stretches(model.time, step0, n_steps), statics, step0)
    jitted = jax.jit(run)
    expected = model._expected_params

    def run_fn(state, params, carry=None):
        validate_params(params, expected)
        if carry is None:
            if step0 != 0:
                raise ValueError(
                    f"the model is at step {step0}, and carry=None starts the model carry "
                    "at step 0, which would put scheduled components out of step; pass "
                    "carry={'model': <the model carry at that step>, "
                    "'outputs': plan.device_init(jax.numpy)}")
            carry = {"model": model.initial_carry(state), "outputs": plan.device_init(jnp)}
        require_x64(*jax.tree_util.tree_leaves((state, params, carry)))
        return jitted(state, params, carry)

    run_fn.emit_times = emit_times
    return run_fn


def _require_pure(plan, who):
    """Refuse a plan that needs more than the device: ``who`` is a pure function."""
    from climt.io.plan import Checkpoint

    if plan.root is not None:
        raise ValueError(f"{who} needs an in-memory plan, OutputPlan(None, outputs); "
                         f"this plan writes to {plan.root}")
    if any(isinstance(e, Checkpoint) for e in plan.entries):
        raise ValueError(f"{who} cannot write a Checkpoint; use run()")
    if plan.host:
        raise ValueError(f"{who} cannot run a host step ("
                         + ", ".join(a.name for a in plan.host) + "); use run()")


def _run_stretches(model, plan, stretches, statics, step0):
    """``(run, emit_times)``: the pure ``run(state, params, {"model", "outputs"})`` of
    the bound ``plan`` over ``stretches``, the first at the plan's step ``step0``."""
    kernels = [_kernel(model, plan, s, statics) for s in stretches]
    emit_times = {}
    for s in stretches:
        for name in s.emits:
            emit_times.setdefault(name, []).append(s.end_time)

    def run(state, params, carry):
        model_carry, carries = carry["model"], carry["outputs"]
        index, emits = step0, []
        for s, kernel in zip(stretches, kernels):
            state, model_carry, carries, _, emitted = kernel(
                state, params, model_carry, carries, jnp.asarray(index))
            emits.append(emitted)
            index += s.n_steps
        stacked = {}
        for name in emit_times:
            parts = [e[name] for e in emits if name in e]
            stacked[name] = {v: jnp.stack([p[v] for p in parts]) for v in parts[0]}
        return state, {"model": model_carry, "outputs": carries}, stacked

    return run, emit_times


def ensemble_plan_run_function(model, plan, n_steps):
    """``model.ensemble_run_function(n_steps, plan)``; see there.

    The plan is bound to elapsed time from 0, not to the model's clock: the members
    may have different clocks, so its periods count from the start of each call.
    """
    from climt._core.column_model_jax import validate_params
    from climt._core.jax_support import require_x64
    from climt.io.plan import _plain
    from climt.io.schedule import Every

    _require_pure(plan, "ensemble_run_function")
    for output in plan.outputs:
        if not isinstance(output.period, Every):
            raise ValueError(f"{output.name}: ensemble_run_function needs a fixed period, "
                             f"Every(...), not {output.period!r}: members may have different dates")
        steps = output.period.step_multiple(_plain(model._timestep))
        if n_steps % steps:
            raise ValueError(
                f"{output.name}: {n_steps} steps are not a whole number of its periods, "
                f"{output.period!r} or {steps} steps, and the means start empty on each call "
                "of ensemble_run_function")

    statics, start = _statics(model), timedelta(0)
    plan.bind({**model.static_specs, **model.specs}, start, model._timestep, 0, jnp,
              fields={**statics, **model.state})
    run, emit_times = _run_stretches(
        model, plan, plan.stretches(start, 0, n_steps), statics, 0)

    def member(state, params, carry):
        state, carry, emitted = run(
            state, params, {"model": carry, "outputs": plan.device_init(jnp)})
        return state, carry["model"], emitted

    # One step counter for all members keeps each lax.cond a branch. With one per
    # member vmap would turn it into a select, which runs both sides on every step.
    axes = {name: None if name == "step_index" else 0 for name in model._carry}
    batched = jax.jit(jax.vmap(member, in_axes=(0, None, axes), out_axes=(0, axes, 0)))
    expected = model._expected_params

    def run_fn(states, params, carries):
        validate_params(params, expected)
        if jnp.ndim(carries["step_index"]) != 0:
            raise ValueError(
                "carries['step_index'] must be one number for all members, not an array of "
                f"shape {jnp.shape(carries['step_index'])}: with a counter each, radiation and "
                "every other periodic component would run on every step")
        require_x64(*jax.tree_util.tree_leaves((states, params, carries)))
        return batched(states, params, carries)

    run_fn.emit_times = emit_times
    return run_fn
