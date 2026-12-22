"""Exact small-instance audit: python3 -B oracle.py [path/to/repair].

Without a binary, cross-check the DP against enumeration and known answers.
No simulation draws, solver libraries, floating point, or files written.
"""

import itertools
import json
import subprocess
import sys


def original(c):
    """Cheapest assignment of the first |S| rows onto each column set S."""
    opt = [(0, ())]
    for s in range(1, 1 << len(c)):
        row = c[s.bit_count() - 1]
        opt.append(min((opt[s ^ (1 << j)][0] + x, opt[s ^ (1 << j)][1] + (j,))
                       for j, x in enumerate(row) if s & (1 << j)))
    return opt[-1]


def profile(c, orig, banned):
    """Minimum legal total cost at EACH attainable number of changed rows.

    For a prefix, only its occupied columns and count constrain continuations.
    Extend into each unused legal column; discard only costlier duplicates
    of the same state. No convexification or budget pruning.
    """
    full = (1 << len(c)) - 1
    states = {0: {0: 0}}
    for i, row in enumerate(c):
        nxt = {}
        forbidden = (1 << orig[i]) if i in banned else 0
        for used, costs in states.items():
            free = full & ~(used | forbidden)
            while free:
                bit = free & -free
                free ^= bit
                j = bit.bit_length() - 1
                dest = nxt.setdefault(used | bit, {})
                for r, value in costs.items():
                    count, new = r + (j != orig[i]), value + row[j]
                    if count not in dest or new < dest[count]:
                        dest[count] = new
        states = nxt
    return states[full]


def brute(c, orig, banned):
    best, costs = None, {}
    for p in itertools.permutations(range(len(c))):
        value = sum(c[i][p[i]] for i in range(len(c)))
        best = value if best is None else min(best, value)
        changed = {i for i in range(len(c)) if p[i] != orig[i]}
        if changed.issuperset(banned):
            r = len(changed)
            costs[r] = min(costs.get(r, value), value)
    return best, costs


def chain(n, returns):
    # Identity is uniquely optimal. Below the barrier, banning row 0 forces
    # a single cycle 0->1->...->r-1->0 costing returns[r].
    c = [[0 if j == i or j == i + 1 else 10 * max(returns.values())
          for j in range(n)] for i in range(n)]
    for r, value in returns.items():
        c[r - 1][0] = value
    return c


def cases():
    # Known answers are (D0, R0, minimum budget-feasible R).
    for name, n, returns, expected in [
        ("inclusive", 5, {2: 21, 5: 20}, (20, 5, 2)),
        ("outside-by-one", 5, {2: 20, 5: 19}, (19, 5, 5)),
        ("wide-integers", 5, {2: 1050000000020, 5: 1000000000019},
         (1000000000019, 5, 5)),
        ("ordinary-tie", 6, {2: 21, 3: 20, 6: 20}, (20, 3, 2)),
        # At R=5 the chord has D=103, strictly cheaper than the point D=105.
        # Its relaxation gives R=3 at budget 105, but the true minimum is 5.
        ("unsupported", 8, {2: 106, 5: 105, 8: 100}, (100, 8, 5)),
        ("large-switch", 16, {2: 22, 16: 20}, (20, 16, 16)),
    ]:
        c = chain(n, returns)
        yield name, c, (0,), expected
        if n <= 8:
            # Reverse the columns and add a constant to each row and column.
            shifted = [[c[i][n - 1 - j] + (3*i - 2*j - n) * 10**12
                        for j in range(n)] for i in range(n)]
            yield name + "-shift", shifted, (0,), expected

    # Two simultaneous, equal-slope switches: only one fits the premium.
    block = chain(4, {2: 55, 4: 50})
    c = [[block[i % 4][j % 4] if i // 4 == j // 4 else 1000
          for j in range(8)] for i in range(8)]
    yield "two-switches", c, (0, 4), (100, 8, 6)

    for k in (1, 3, 7):
        for scale in (0, 10**12):
            c = [[(i - 2*j) * scale for j in range(7)] for i in range(7)]
            yield f"null-{scale}-{k}", c, tuple(range(k)), (0, max(k, 2), max(k, 2))

    # All signed binary 3x3 arrays and every nonempty failure set.
    for bits in range(1 << 9):
        c = [[1 if bits & (1 << (3*i + j)) else -1 for j in range(3)]
             for i in range(3)]
        for mask in range(1, 8):
            bans = tuple(i for i in range(3) if mask & (1 << i))
            yield f"binary-{bits}-{mask}", c, bans, None

    for n in (*range(2, 9), 10, 12, 14, 16):
        for k in (range(1, n + 1) if n <= 8 else (n // 2,)):
            c = [[((i - j)**4 + (3*i - j + k)**2 + k*i*j*(i - j))
                  % (4*k + 1) - 2*k for j in range(n)] for i in range(n)]
            yield f"signed-{n}-{k}", c, tuple(range(n - k, n)), None


def check(c, banned, expected, result):
    n = len(c)
    base, orig = original(c)

    def total(p):
        return sum(row[j] for row, j in zip(c, p))

    if result is not None:
        for key in ("orig", "ordinary", "plan"):
            p = result[key]
            assert type(p) is list and all(type(j) is int for j in p), (key, p)
            assert sorted(p) == list(range(n)), (key, p)
        for key in ("lower", "d0", "d"):
            assert type(result[key]) is int, (key, result[key])
        orig = result["orig"]  # Any optimum is valid; bans are relative to it.
        assert total(orig) == base, (total(orig), base)

    costs = profile(c, orig, banned)
    if n <= 8:
        assert (base, costs) == brute(c, orig, banned), (base, costs)
    d0, r0 = min((value - base, r) for r, value in costs.items())
    optimum = min(r for r, value in costs.items() if 20 * (value - base) <= 21 * d0)
    if expected is not None:
        assert (d0, r0, optimum) == expected, (d0, r0, optimum, expected)

    if result is not None:
        for key, damage, count in (("ordinary", "d0", r0), ("plan", "d", optimum)):
            p = result[key]
            assert all(p[i] != orig[i] for i in banned), (key, p, banned)
            r = sum(a != b for a, b in zip(orig, p))
            assert r == count, (key, r, count, costs)
            assert total(p) - base == result[damage], (key, total(p) - base, result)
        assert result["d0"] == d0, (result["d0"], d0)
        assert 20 * result["d"] <= 21 * d0, (result["d"], d0)
        assert result["lower"] == optimum, (result["lower"], optimum)


def main():
    if not __debug__ or len(sys.argv) > 2:
        raise SystemExit("Run with assertions enabled: python3 -B oracle.py [path/to/repair]")
    suite = list(cases())
    lines = None
    if len(sys.argv) == 2:
        data = "".join(" ".join(map(str, (len(c), len(bans), *bans, *itertools.chain(*c))))
                       + "\n" for _, c, bans, _ in suite)
        lines = subprocess.run([sys.argv[1], "check"], input=data, text=True,
                               stdout=subprocess.PIPE, check=True).stdout.splitlines()
        assert len(lines) == len(suite), (len(lines), len(suite))
    for i, (name, c, bans, expected) in enumerate(suite):
        try:
            result = None if lines is None else json.loads(lines[i])
            if lines is not None:
                assert isinstance(result, dict), result
            check(c, bans, expected, result)
        except Exception as error:
            raise RuntimeError(f"case {i + 1}: {name}, bans={bans}") from error
    print(f"{len(suite)} subset-DP cases (n=2..16), "
          f"{sum(len(c) <= 8 for _, c, _, _ in suite)} also enumerated; "
          + ("no binary supplied" if lines is None else "all binary answers exact"))


if __name__ == "__main__":
    main()
