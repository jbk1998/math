"""Verify the finite evidence for Repairing a random assignment after simultaneous failures: cost and disruption."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
from fractions import Fraction
import hashlib
import io
from math import log, sqrt
from pathlib import Path
import subprocess
import sys
import tempfile

if not __debug__:
    raise SystemExit("Assertions are required. Remove -O and unset PYTHONOPTIMIZE.")

ROOT = Path(__file__).resolve().parent
EXP = ROOT / "experiment"
CHECKS = ("quotes", "translation", "lift", "queries", "lists", "cycles", "overlap")
sys.path.insert(0, str(EXP))


def integrity():
    files = ["README.md", "verify.py", "checks/expected.txt",
             *(f"checks/{name}.py" for name in CHECKS)]
    files += [f"experiment/{name}" for name in (
        "assign.hpp", "repair.cpp", "repair.hpp", "oracle.py", "strict.py",
        "witness.py", "rows.jsonl")]
    manifest = ROOT / "SHA256SUMS"
    if not manifest.is_file():
        raise SystemExit("Run verify.py from the extracted reproducibility.zip.")
    for expected, name in zip(manifest.read_text("ascii").splitlines(), sorted(files), strict=True):
        digest = hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
        if expected != f"{digest}  {name}":
            raise SystemExit(f"Checksum or manifest mismatch: {name}")
    print(f"SHA256SUMS: {len(files)} files OK", flush=True)


def table():
    import strict
    rows = [strict.parse(line) for line in (EXP / "rows.jsonl").read_bytes().splitlines()]
    assert [d["id"] for d in rows] == list(range(4200, 4232))
    for d in rows:
        assert (d["n"], d["k"], d["group"]) == (16384, 128, 0)
        assert d["k"] <= d["hull"] <= d["lb"] <= d["inc"][0]
        assert d["inc"][0] <= d["mixed"] <= d["support"] <= d["r0"] <= d["n"]
        assert 0 < 20*d["d0"] <= 20*d["inc"][1] <= 21*d["d0"] < 20*d["avg"][1]
        assert 0 <= d["solves"] - d["root"] <= 40
    changes = [(d["id"], d["hull"], d["lb"]) for d in rows if d["hull"] != d["lb"]]
    assert changes == [(4206, 1303, 1304)]

    def saving(key):
        # Equal weight per instance. No rounding until the final display.
        return sum(Fraction(100 * (d["r0"] - (d[key][0] if key == "inc" else d[key])),
                            d["r0"]) for d in rows) / len(rows)

    print("Mean percentage saved       feasible     upper bound")
    for label, upper, lower, expected in (
        ("Supporting price", "support", "hull", ("29.480956", "30.309128")),
        ("With cycle exchanges", "mixed", "hull", ("29.883378", "30.309128")),
        ("With bounded branching", "inc", "lb", ("29.999451", "30.307492")),
    ):
        pair = tuple(f"{float(saving(key)):.6f}" for key in (upper, lower))
        assert pair == expected, (label, pair)
        print(f"{label:<25} {pair[0]:>11}%    {pair[1]:>11}%")
    feasible = [100*(1-Fraction(d["inc"][0], d["r0"])) for d in rows]
    premium = [100*(Fraction(d["avg"][1], d["d0"])-1) for d in rows]
    h = sqrt(16384/128)
    # D-hat is d0 / (k * 2^82); R-hat is r0 / (k * h).
    extrapolated = [100*log(h)/sqrt(h) * sqrt(3 / (8*(d["r0"]/(128*h)) *
                    (d["d0"]/(128 << 82)))) for d in rows]
    print(f"Feasible saving range: {float(min(feasible)):.6f}% to {float(max(feasible)):.6f}%")
    print(f"Automatic fee: mean premium {float(sum(premium)/len(rows)):.6f}%; "
          f"mean leading term {sum(extrapolated)/len(rows):.6f}%")
    print("4206: lower count 1303 -> 1304. Automatic fee over budget: 32/32.", flush=True)
    return rows


def intermediate(d):
    """Check all four extra permutations, not just the scalar outputs."""
    n, ref, q = d["n"], d["orig"], d["d0"]
    graph = [{} for _ in range(n)]
    floor = 45 << 82
    for i, j, w in d["edges"]:  # indices, uniqueness and nonnegativity checked by witness
        assert w < floor
        graph[i][j] = w
    for i in d["bans"]:
        del graph[i][ref[i]]

    def pair(name):
        plan = d[name]
        assert sorted(plan) == list(range(n)), name
        bill = sum(row[j] for row, j in zip(graph, plan)) - d["base"]
        assert bill >= q
        return sum(a != b for a, b in zip(plan, ref)), bill

    def tight(name, proof):
        # At a minimizer every chosen arc attains that row's dual minimum.
        num, den, v = proof
        vmax = max(v)
        for i, j in enumerate(d[name]):
            u = den*graph[i][j] + num*(j != ref[i]) - v[j]
            assert u + vmax <= den*floor + num
            assert all(u + v[t] <= den*w + num*(t != ref[i]) for t, w in graph[i].items())

    a, x = pair("supporting")
    z, y = pair("opposite")
    m, b = pair("exchanged")
    assert a == d["support"] and a - z == d["jump"] > 0 and m == d["mixed"]
    assert 20*max(x, b) <= 21*q < 20*y
    last = d["proofs"][-1]
    assert last[:2] == [y-x, a-z]
    tight("supporting", last)
    # Same priced objective as the certified supporting optimum.
    assert last[1]*y + last[0]*z == last[1]*x + last[0]*a
    assert list(pair("automatic")) == d["avg"] and 20*d["avg"][1] > 21*q
    automatic = d["proofs"][4]
    assert automatic[:2] == [q, d["r0"]]
    tight("automatic", automatic)


def replay(binary, row):
    import strict
    case = row["id"]
    try:
        raw = subprocess.check_output([binary, "16384", "128", str(case), "0", "show"])
        d = strict.parse(raw)
        del raw
        # All original fields except timing must match, including counters
        # and the ancillary trial results. Extra keys are the witnesses.
        for key, value in row.items():
            if d[key] != value:
                raise ValueError(f"{key}: expected {value}, got {d[key]}")
        with redirect_stdout(io.StringIO()):
            strict.witness.verify(d)
        intermediate(d)
        shared = sum(o != old and b != old for old, o, b in
                     zip(d["orig"], d["ordinary"], d["plan"], strict=True))
        moved = d["inc"][0]
        assert d["k"] <= shared <= moved
        return case, shared, moved
    except Exception as exc:
        raise RuntimeError(f"Failed instance {case}") from exc


def run_python(path, *args):
    subprocess.run([sys.executable, "-B", path, *args], check=True)


def full(rows, jobs):
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp) / "repair"
        print("Compiling the solver from source ...", flush=True)
        subprocess.run(["g++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                        "-fsanitize=signed-integer-overflow", "-fno-sanitize-recover=all",
                        EXP / "repair.cpp", "-o", binary], check=True)
        run_python(EXP / "oracle.py", binary)
        with ProcessPoolExecutor(max_workers=jobs) as workers:
            results = workers.map(replay, [binary]*len(rows), rows)
            overlap = []
            for i, (case, shared, moved) in enumerate(results, 1):
                overlap.append(Fraction(shared, moved))
                print(f"{i:2d}/{len(rows)}  {case}: record, permutations and bounds OK; "
                      f"overlap {shared}/{moved}", flush=True)
    print(f"Mean overlap with ordinary repair: {float(100*sum(overlap)/len(rows)):.6f}%")
    print("Full replay: 32/32 regenerated and certified.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="also rebuild and check all 32 instances")
    parser.add_argument("--jobs", type=int, default=1, help="parallel instances for --full (default 1)")
    args = parser.parse_args()
    if not 1 <= args.jobs <= 32 or (args.jobs != 1 and not args.full):
        parser.error("use --jobs 1..32 with --full")
    integrity()
    rows = table()
    run_python(EXP / "strict.py", "--test")
    actual = []
    for check in CHECKS:
        print(f"{check}:", flush=True)
        output = subprocess.check_output(
            [sys.executable, "-B", ROOT / "checks" / f"{check}.py"], text=True)
        print(output, end="", flush=True)
        actual.extend(output.splitlines())
    expected = (ROOT / "checks" / "expected.txt").read_text("ascii").splitlines()
    if actual != expected:
        raise SystemExit("Finite checks differ from checks/expected.txt")
    if args.full:
        full(rows, args.jobs)
    else:
        run_python(EXP / "oracle.py")
        print("Quick checks OK. Stored summaries only; use --full to regenerate certificates.")


if __name__ == "__main__":
    main()
