"""Strict entry point for the frozen finite-b3d7718 solver's show/probe format."""
import json
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run without -O or PYTHONOPTIMIZE. The frozen checker requires assertions.")

HERE = Path(__file__).resolve().parent
SOURCE = HERE
sys.path.insert(0, str(SOURCE))
import witness


def integer_array(x):
    if type(x) is list:
        for item in x:
            integer_array(item)
    elif type(x) is not int:
        raise ValueError("Integer or nested integer array required in certificate")


def fields(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("Duplicate JSON field")
    return result


def parse(raw):
    record = json.loads(raw, object_pairs_hook=fields)
    if type(record) is not dict:
        raise ValueError("Expected a record")
    for key, value in record.items():
        if key not in ("sec", "wall"):  # unused timing metadata
            integer_array(value)
    if not 1 <= record["k"] <= record["n"] or record["n"] < 2:
        raise ValueError("Expected nonempty bans on an assignment of size at least two")
    return record


def verify(raw, extra=None):
    witness.verify(parse(raw), None if extra is None else parse(extra))


def regression():
    # Identity has cost 0. Ban (0,0). The 3-cycle costs 20, the swap
    # costs 21, exactly 105%. Thus a claimed lower bound of 3 is false.
    costs = [[0, 0, 21], [21, 0, 0], [20, 100, 0]]
    data = dict(n=3, k=1, id=0, group=0, orig=[0, 1, 2], bans=[0],
                ordinary=[1, 2, 0], base=0, d0=20, r0=3, root=2,
                inc=[2, 21], plan=[1, 0, 2], hull=2, lb=2, tree=[],
                proofs=[[0, 1, [0]*3], [1, 4, [81, -1, 0]]],
                edges=[[i, j, w] for i, row in enumerate(costs)
                       for j, w in enumerate(row)])
    verify(json.dumps(data))
    data.update(inc=[3, 20], plan=[1, 2, 0], lb=3)
    for value in [-1e32, False, -(10**32)]:
        data["tree"] = [[[], [], [0, 1, [value]*3]]]
        try:
            verify(json.dumps(data))
        except (ValueError if type(value) is not int else AssertionError):
            continue
        raise AssertionError("Accepted a false lower bound")
    print("Valid boundary plan accepted. All three false certificates rejected.")


if __name__ == "__main__":
    if sys.argv[1:] == ["--test"]:
        regression()
    elif len(sys.argv) in (2, 3):
        verify(*(Path(name).read_bytes() for name in sys.argv[1:]))
    else:
        raise SystemExit("Usage: python -B strict.py --test | show.json [probe.json]")
