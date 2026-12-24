"""The JAX side of an ``OutputPlan``: one jitted stretch kernel shared by
``JaxColumnModel`` and ``JaxGCM``.

A stretch (the steps between two cuts) is one ``lax.scan``.  Each step calls the
model's ``_step``, then ``plan.filter_step`` (the windows of every ``Mean``) and
``plan.device_step`` (each device analysis gated by ``lax.cond`` on its sample
schedule), then writes the filtered fields each host analysis samples into a buffer preallocated for the stretch.  The stretch's
emits are computed at the end, inside the same jitted function, so the only
arrays a ``run`` copies to the host are the emitted ones and the host buffers;
the state and the carries stay on the device.

Imported only by the builders' plan branches, so ``import climt`` stays free of
``climt.io`` and of JAX.
"""
import jax
import jax.numpy as jnp
import numpy as np
from jax import lax

from climt.io.plan import when

__all__ = ("make_stretch_kernel", "run_plan", "run_with_plan", "plan_run_function")


def make_stretch_kernel(step_fn, plan, n_steps, host_samples, static_fields, emits=()):
    """A jitted ``f(state, params, model_carry, analysis_carries, step_index0)
    -> (state, model_carry, analysis_carries, host_buffers, emitted)``.

    ``step_fn(state, params, carry) -> (state, carry)`` is one model step;
    ``step_index0`` the model's step index before the stretch (a traced int, so
    one compiled kernel serves every stretch of the same shape).  ``plan`` must
    be bound.  ``host_samples`` maps a host analysis to its number of samples in
    the stretch; ``host_buffers[name][field]`` has that many rows, in step order.
    ``emitted`` is ``plan.device_emit`` for the analyses in ``emits`` (static).
    ``static_fields`` (numpy, not traced) are merged under the state into the
    fields every analysis sees.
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
            carries = plan.filter_step(carries, fields, step_index, jnp)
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

    The key is the stretch shape and the plan's signature, plus the sample
    and window gates (period and offset), which the kernel bakes in as constants, and the
    plan itself (the kernel closes over it: a resumed run's new plan compiles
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

    ``carry = {"model": model carry, "analyses": device carries}``; None gives
    the initial carry of both.  ``emitted = {name: {var: array}}`` stacks, along a
    new first axis, every emit of the analyses that emit in the run;
    ``f.emit_times`` gives their times.  The plan is bound at the model's
    current time and step index, which fix the stretches and the sample grid;
    the function does not advance the model or the plan, so give each
    ``run_function`` a plan of its own.  ``carry=None`` starts the model carry
    at step 0, so it is refused (``ValueError``) on a model whose step index is
    not 0: pass ``{"model": model carry, "analyses": plan.device_init(jnp)}``
    with the model carry that goes with the model's step index.
    """
    from climt._core.column_model_jax import validate_params
    from climt._core.jax_support import require_x64

    if plan.root is not None:
        raise ValueError("run_function needs an in-memory plan, OutputPlan(None, analyses); "
                         f"this plan writes to {plan.root}")
    if any(getattr(a, "on", None) == "checkpoint" for a in plan.analyses):
        raise ValueError("run_function cannot write a Checkpoint; use run()")
    if plan.host:
        raise ValueError("run_function cannot run a host analysis ("
                         + ", ".join(a.name for a in plan.host) + "); use run()")
    statics = bind_plan(model, plan)
    step0 = model.step_index
    stretches = plan.stretches(model.time, step0, n_steps)
    kernels = [_kernel(model, plan, s, statics) for s in stretches]
    emit_times = {}
    for s in stretches:
        for name in s.emits:
            emit_times.setdefault(name, []).append(s.end_time)

    def run(state, params, carry):
        model_carry, carries = carry["model"], carry["analyses"]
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
        return state, {"model": model_carry, "analyses": carries}, stacked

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
                    "'analyses': plan.device_init(jax.numpy)}")
            carry = {"model": model.initial_carry(state), "analyses": plan.device_init(jnp)}
        require_x64(*jax.tree_util.tree_leaves((state, params, carry)))
        return jitted(state, params, carry)

    run_fn.emit_times = emit_times
    return run_fn
