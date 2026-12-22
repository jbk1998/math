"""Exact finite certificates of the safe-raise identity; re-average frozen budgets."""
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import log, pi
from pathlib import Path
from statistics import mean


def compressed_lift(cost, failed):
    """Aligned row differences, not necessarily nonnegative. Return explicit raises."""
    rows = range(len(cost))
    distance = [row.copy() for row in cost]
    for via, i, j in product(rows, repeat=3):
        distance[i][j] = min(distance[i][j], distance[i][via] + distance[via][j])
    for i in rows:
        assert distance[i][i] == 0
    matrix = {(i, j): distance[i][j] if i != j else
              min(cost[i][v] + distance[v][i] for v in rows if v != i)
              for i in failed for j in failed}
    value, assignment = min((sum(matrix[i, j] for i, j in zip(failed, perm)), perm)
                            for perm in permutations(failed))
    # Super-source with free edges to every column. Relax difference constraints.
    mate = dict(zip(failed, assignment))
    z = dict.fromkeys(failed, 0)
    for _ in range(len(failed) - 1):
        for i, j in product(failed, repeat=2):
            z[j] = min(z[j], z[mate[i]] + matrix[i, j] - matrix[i, mate[i]])
    a = {i: matrix[i, mate[i]] - z[mate[i]] for i in failed}
    assert all(a[i] + z[j] <= matrix[i, j] for i, j in matrix)
    t = [a[i] + z[i] if i in a else 0 for i in rows]
    assert min(t) >= 0 and sum(t) == value
    return value, t


def verify(array, counts):
    rows = range(len(array))
    perms = list(permutations(rows))
    bills = [(sum(array[i][j] for i, j in enumerate(p)), p) for p in perms]
    best, winner = min(bills)
    counts["matrices"] += 1
    counts["tied"] += sum(c == best for c, _ in bills) > 1
    diff = [[array[i][winner[j]] - array[i][winner[i]] for j in rows] for i in rows]
    counts["negative_arc"] += min(map(min, diff)) < 0
    # Independent upper bound: cheapest multiset of original permutations
    # covering the failed rows, allowing overlap. No shortest paths in this DP.
    costs = {}
    for c, p in bills:
        mask = sum(1 << i for i in rows if p[i] != winner[i])
        costs[mask] = min(costs.get(mask, c - best), c - best)
    cover = {0: 0}
    for size in range(1, len(array) + 1):
        for failed in combinations(rows, size):
            f = sum(1 << i for i in failed)
            cover[f] = min(c + cover[f & ~m] for m, c in costs.items() if m & f)
            legal = min(c for m, c in costs.items() if m & f == f)
            value, t = compressed_lift(diff, failed)
            assert all(sum(t[i] for i in failed if m & (1 << i)) <= c
                       for m, c in costs.items())
            assert sum(t) == cover[f] == value <= legal
            counts["sets"] += 1
            counts["strict_gap"] += value < legal
            counts["unsafe_quote_sum"] += sum(cover[1 << i] for i in failed) > value


def budgets():
    path = Path(__file__).resolve().parents[1] / "experiment" / "rows.jsonl"
    ds = [d for d in map(json.loads, path.read_text().splitlines())
          if (d["n"], d["k"], d["group"]) == (16384, 128, 0) and 4200 <= d["id"] < 4232]
    assert sorted(d["id"] for d in ds) == list(range(4200, 4232))
    for d in ds:
        assert d["k"] <= d["lb"] <= d["inc"][0] <= d["r0"]
        assert 0 < 20*d["d0"] <= 20*d["inc"][1] <= 21*d["d0"]
    for key in ("inc", "lb"):
        saved = mean(Fraction(d["r0"] - (d[key][0] if key == "inc" else d[key]),
                              d["r0"]) for d in ds)
        print("mean saving", key, f"{float(100*saved):.6f}%")
    print("5% leading term (not a prediction here):",
          round(128 * (1 + log(128))**2 * 9/(4*pi*pi*.05), 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    counts = Counter()
    for n in (2, 3):
        for bits in product((0, 1), repeat=n*n):
            verify([bits[i*n:(i+1)*n] for i in range(n)], counts)
    for edges in product((1, 3), repeat=12):
        it = iter(edges)
        verify([[0 if i == j else next(it) for j in range(4)] for i in range(4)], counts)
    for price in (3, 10, 10**6):
        hub = [[0, price, 1], [price, 0, 1], [1, 1, 0]]
        assert compressed_lift(hub, (0, 1))[0] == 4
        assert min(sum(hub[i][p[i]] for i in range(3))
                   for p in permutations(range(3)) if p[0] != 0 and p[1] != 1) == price+2
    print(dict(sorted(counts.items())))
    budgets()
