"""Signatures: what tells one plan from another when a run resumes.

A signature is a tuple whose ``repr`` is the same in every process."""
import hashlib
import types


def _const_repr(value):
    """``repr`` of a code constant that is the same in every process: nested code
    objects by their digest, frozensets sorted (their order follows the
    per-process string hash)."""
    if isinstance(value, types.CodeType):
        return "code:" + _code_digest(value)
    if isinstance(value, frozenset):
        return "frozenset(" + repr(sorted(_const_repr(v) for v in value)) + ")"
    if isinstance(value, tuple):
        return "(" + ", ".join(_const_repr(v) for v in value) + ",)"
    return repr(value)


def _code_digest(code):
    h = hashlib.sha256(code.co_code)
    h.update(_const_repr(code.co_consts).encode())
    h.update(repr(code.co_names).encode())
    return h.hexdigest()


_SIMPLE = (int, float, complex, str, bytes, bool, type(None))


def value_repr(value):
    """Simple values (numbers, strings, tuples of them) by ``repr``; anything else
    by its type, since its ``repr`` may hold a memory address."""
    if isinstance(value, _SIMPLE):
        return repr(value)
    if isinstance(value, tuple):
        return "(" + ", ".join(value_repr(v) for v in value) + ",)"
    return "<" + type(value).__qualname__ + ">"


def function_signature(fn):
    """``(module, qualname, digest)``: the digest covers the bytecode, constants
    and names, and the simple values of defaults and closure cells, so two
    functions defined in the same place with different bodies differ, and the
    same function gives the same value in every process."""
    code = getattr(fn, "__code__", None)
    if code is None:
        digest = None
    else:
        h = hashlib.sha256(_code_digest(code).encode())
        h.update(value_repr(tuple(getattr(fn, "__defaults__", None) or ())).encode())
        cells = []
        for cell in getattr(fn, "__closure__", None) or ():
            try:
                cells.append(cell.cell_contents)
            except ValueError:   # an empty cell
                cells.append(None)
        h.update(value_repr(tuple(cells)).encode())
        digest = h.hexdigest()
    return (getattr(fn, "__module__", None), getattr(fn, "__qualname__", repr(fn)), digest)
