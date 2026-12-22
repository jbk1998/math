"""Exact finite checks for Section 6. Run with Python 3.11+ (standard library).

The identity is an original optimum. A ban mask forbids selected diagonal
cells. Enumerate every legal permutation; no assignment solver is needed.
These checks test deterministic certificates, not the probability limits.
"""

from collections import Counter
from functools import cache
from heapq import heappop, heappush
from itertools import combinations, permutations, product
from math import inf
from random import Random

if not __debug__:
    raise SystemExit("Run without -O or PYTHONOPTIMIZE: the checks use assertions.")


def instances():
    for n, alphabet in [(3, 3), (4, 2)]:
        for cells in product(range(alphabet), repeat=n * (n - 1)):
            it = iter(cells)
            matrix = [[0 if i == j else next(it) for j in range(n)] for i in range(n)]
            for ban in range(1, 1 << n):
                yield matrix, ban, None

    # Example 6.4, in thousandths. Vary both the return and the shortcut.
    for back, shortcut in product((1050, 10000), (10000, 61)):
        matrix = [[0, 0, 10000, shortcut],
                  [1060, 0, 0, 10000],
                  [back, 10000, 0, 0],
                  [1000, 10000, 10000, 0]]
        yield matrix, 1, 3 if back == 1050 else 4

    rng = Random(314159)
    for n, draws in [(5, 700), (6, 320), (7, 120)]:
        for _ in range(draws):
            matrix = [[0 if i == j else rng.randrange(24) for j in range(n)]
                      for i in range(n)]
            yield matrix, rng.randrange(1, 1 << n), None


@cache
def candidates(n):
    result = []
    for a in permutations(range(n)):
        fixed = sum(1 << i for i, j in enumerate(a) if i == j)
        result.append((a, n - fixed.bit_count(), fixed))
    return result


def cycle_gap(matrix, ban, a, p, d):
    """Fee p/d. Multiply all monetary quantities including the gap by d."""
    n = len(a)
    arcs = []
    for i, row in enumerate(matrix):
        for j, col in enumerate(a):
            if i == col and ban & (1 << i):
                continue
            label = (i != col) - (i != a[i])
            weight = d * (row[col] - row[a[i]]) + p * label
            arcs.append((i, j, weight, label))

    # Bellman-Ford from a zero-cost super-source. Potentials telescope on
    # cycles and leave all arcs of the reference assignment tight.
    h = [0] * n
    for _ in range(n - 1):
        for i, j, w, _ in arcs:
            h[j] = min(h[j], h[i] + w)
    graph = [[] for _ in a]
    for i, j, w, label in arcs:
        slack = w + h[i] - h[j]
        assert slack >= 0
        graph[i].append((j, slack, label))

    # Dijkstra: only the first two distinct residues at a vertex expand.
    gap = inf
    for start in range(n):
        queue = [(0, start, 0)]
        settled = [set() for _ in a]
        while queue:
            cost, i, residue = heappop(queue)
            if residue in settled[i] or len(settled[i]) == 2:
                continue
            if i == start and residue != 0:
                gap = min(gap, cost)
                break
            settled[i].add(residue)
            for j, slack, label in graph[i]:
                heappush(queue, (cost + slack, j, (residue + label) % d))
    return gap


def check_minimax(best, bill):
    # Higher premiums at a fixed count cannot improve either objective.
    # For every choice of ordinary count R0, scale x and y by D0 R0.
    for r0, premium in best.items():
        if premium == 0:
            points = [(r0 * e, bill * r) for r, e in best.items()]
            t = min(max(x, y) for x, y in points)
            v = min(x + y for x, y in points)
            assert v <= 2 * t and v <= bill * r0
            for x, y in points:
                if x + y == v:
                    assert t <= max(x, y) <= 2 * t


def check(matrix, ban, example, counts):
    raw = [(sum(matrix[i][j] for i, j in enumerate(a)), r, a)
           for a, r, fixed in candidates(len(matrix)) if not fixed & ban]
    bill = min(raw)[0]
    plans = [(cost - bill, r, a) for cost, r, a in raw]
    best = {}
    for e, r, _ in plans:
        best[r] = min(e, best.get(r, e))
    if bill > 0:
        check_minimax(best, bill)
        counts["minimax"] += 1

    # One crossing per pair of counts. Test every tied reference A there.
    for rz, ra in combinations(sorted(best), 2):
        ea, ez = best[ra], best[rz]
        p, d = ez - ea, ra - rz
        v = d * ea + p * ra
        if p <= 0 or any(d * e + p * r < v for r, e in best.items()):
            continue
        gap = min((d * e + p * r - v for e, r, _ in plans if (r - ra) % d),
                  default=inf)
        for e, r, a in plans:
            if (e, r) == (ea, ra):
                assert cycle_gap(matrix, ban, a, p, d) == gap
                counts["gaps"] += 1

        # Each bound uses the same gap for all the tied references.
        def count_bound(b):
            return min(ra, (v + gap - d * b + p - 1) // p) if gap != inf else ra

        def premium_bound(m):
            return min(d * ez, v + gap - p * m) if gap != inf else d * ez

        budgets = {e for e, _, _ in plans if ea <= e < ez} | {ez - 1}
        for b in budgets:
            optimum = min(r for r, e in best.items() if e <= b)
            assert (v - d * b + p - 1) // p <= count_bound(b) <= optimum <= ra
            counts["budgets"] += 1
        for m in range(rz, ra):
            optimum = min(e for r, e in best.items() if r <= m)
            assert v - p * m <= premium_bound(m) <= d * optimum <= d * ez
            counts["caps"] += 1

        if example is not None:
            assert (bill, ra, rz, p, v) == (1000, 4, 2, 60, 240)
            winners = {a for e, r, a in plans if d * e + p * r == v}
            assert winners == {(1, 0, 2, 3), (1, 2, 3, 0)}
            if example == 3:
                assert gap == d * 20
            else:
                assert best[3] >= 9000
            affordable = min(r for r, e in best.items() if e <= 50)
            assert count_bound(50) == affordable == example
            capped = min(best[2], best[3])
            assert premium_bound(3) == d * capped
            assert capped == (50 if example == 3 else 60)
            if matrix[0][3] == 61:
                shortcut = next(e for e, _, a in plans if a == (3, 1, 2, 0))
                assert d * shortcut + 2 * p - v == d
            counts["examples"] += 1


def support_search():
    """Try every improving crossing optimizer, including ties (§6.6)."""
    counts = Counter()
    for costs in product(range(4), repeat=5):
        e = {r: x - min(costs) for r, x in enumerate(costs, 2)}
        low = min(e, key=lambda r: (e[r], r))
        high = min(e, key=lambda r: (e[r] + 5*r, r))
        assert high == 2

        def search(a, z, budget, target, optimum):
            # Targets are doubled for monetary tests (half-unit steps).
            p, d = e[z] - e[a], a - z
            assert 0 < p <= 5*d and d > 0
            value = {r: d*e[r] + p*r for r in e}
            best = min(value.values())
            counts["crossings"] += 1
            if best == value[a]:
                counts["equal"] += 1
                if budget:
                    assert (2*best - d*target + 2*p - 1)//(2*p) <= optimum <= a
                else:
                    assert best - p*target <= d*optimum <= d*e[z]
                return
            for r, v in value.items():
                if v == best:
                    assert z < r < a
                    left = 2*e[r] <= target if budget else r > target
                    search(r if left else a, z if left else r, budget, target, optimum)

        for b in range(7):
            counts["money"] += 1
            optimum = min(r for r in e if 2*e[r] <= b)
            if 2*e[high] <= b:
                assert high == optimum
            else:
                search(low, high, True, b, optimum)
        for m in e:
            counts["caps"] += 1
            optimum = min(e[r] for r in e if r <= m)
            if low <= m:
                assert e[low] == optimum
            else:
                search(low, high, False, m, optimum)
    print("support:", dict(sorted(counts.items())))
    assert counts == dict(caps=5120, crossings=4612, equal=3936, money=7168)


if __name__ == "__main__":
    support_search()
    totals = Counter()
    for matrix, ban, example in instances():
        check(matrix, ban, example, totals)
        totals["instances"] += 1
    assert totals == dict(instances=67687, gaps=30671, caps=25721, budgets=26881,
                          minimax=33024, examples=4)
    print("cycles:", *(f"{k}={totals[k]}" for k in
                       ("instances", "gaps", "caps", "budgets", "minimax", "examples")))
