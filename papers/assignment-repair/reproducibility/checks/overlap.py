"""Finite overlap, mark spacing and payment checks for Appendix G."""
from collections import Counter
from itertools import permutations, product
from math import factorial

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def cycles(p, vertices):
    left = set(vertices)
    result = []
    while left:
        start = i = min(left)
        cycle = []
        while i in left:
            left.remove(i)
            cycle.append(i)
            i = p[i]
        assert i == start
        result.append(cycle)
    return result


def split(a, b, shared, exterior):
    # Reconstruct B on its moved set: shared arrows, one connection from
    # each run end, and cycles disjoint from A. Runs can have length one.
    common = {i: a[i] for i in shared if a[i] == b[i]}
    starts = shared - set(common.values())
    ends = shared - common.keys()
    visited = set()
    for i in starts:
        while i in common:
            assert i not in visited
            visited.add(i)
            i = common[i]
        visited.add(i)
        assert i in ends
    whole = cycles(a, shared - visited)
    assert all(all(i in common for i in cycle) for cycle in whole)
    recovered = common.copy()
    left = exterior.copy()
    landings = []
    for end in ends:
        i = end
        while b[i] in exterior:
            recovered[i] = b[i]
            i = b[i]
            left.remove(i)
        recovered[i] = b[i]
        landings.append(b[i])
    assert sorted(landings) == sorted(starts)
    pure = cycles(b, left)
    for cycle in pure:
        recovered.update(zip(cycle, cycle[1:] + cycle[:1]))
    assert recovered == {i: b[i] for i in shared | exterior}
    return ends, len(whole), len(pure)


def marks(a, sa, shared, runs, totals):
    # Each distinct ordered sample has exactly one prefix preceding its
    # last mark. The number of flags may genuinely depend on the order.
    parts = cycles(a, sa)
    size = len(shared)
    for length in range(1, size + 1):
        for mark in permutations(shared, length):
            if tuple(sorted(mark)) == mark:
                totals["sets"] += 1
                if any(set(mark).isdisjoint(c) for c in parts):
                    totals["missed"] += 1
            # t < this distance iff the mark remains unflagged. Its own
            # cycle length is the first cutoff if there is no prior mark.
            cutoffs = []
            seen = set()
            for i in mark:
                cycle = next(c for c in parts if i in c)
                distances = [abs(cycle.index(i) - j)
                             for j, v in enumerate(cycle) if v in seen]
                cutoffs.append(min([len(cycle)] + distances +
                                   [len(cycle)-x for x in distances]))
                seen.add(i)
            for t in range(1, len(a)+1):
                assert t*(sum(x > t for x in cutoffs) - runs) <= size
            totals["orders_times_t"] += len(a)


def trees(n):
    # Root points to itself as a sentinel; every other label must reach it.
    for parent in product(range(n), repeat=n):
        roots = [i for i, j in enumerate(parent) if i == j]
        if len(roots) != 1:
            continue
        reached = set(roots)
        for _ in range(n-1):
            reached.update(i for i, j in enumerate(parent) if j in reached)
        if len(reached) == n:
            yield roots[0], parent


def payments(a, b, sa, sb, ends, parent, totals):
    ja = {(i, a[i]) for i in sa if a[i] != parent[i]}
    new = {(i, b[i]) for i in sb if i not in sa or a[i] != b[i]}
    jb = {(i, j) for i, j in new if j != parent[i]}
    assert not ja & jb  # no residual is charged twice
    free = {i for i, j in new if i in ends and j == parent[i]}
    assert free <= {i for i, _ in ja}
    retained = [i for i, _ in ja | jb if i not in ends]
    prescribed = {i for i in sa if a[i] == parent[i]} | {i for i, _ in new - jb}
    assert len(set(retained)) == len(retained) and prescribed.isdisjoint(retained)
    totals["trees"] += 1
    totals["free"] += bool(free)


def main():
    totals = Counter()
    for n in range(2, 6):
        rooted = list(trees(n)) if n <= 4 else []
        plans = [(p, {i for i, j in enumerate(p) if i != j}) for p in permutations(range(n))]
        for a, sa in plans:
            for b, sb in plans:
                shared = sa & sb
                if not shared:
                    continue
                totals["pairs"] += 1
                ends, _, _ = split(a, b, shared, sb-sa)
                marks(a, sa, shared, len(ends), totals)
                for root, parent in rooted:
                    if root in sa:
                        payments(a, b, sa, sb, ends, parent, totals)
    # A common cycle, a singleton run and an entirely exterior cycle.
    assert split((1, 0, 3, 2, 4, 5, 6), (1, 0, 6, 3, 5, 4, 2),
                 {0, 1, 2}, {4, 5, 6}) == ({2}, 1, 1)
    for j in range(1, 9):
        weights = [2**len(cycles(p, range(j))) for p in permutations(range(j))]
        assert sum(weights) == (j+1)*factorial(j)
        totals["wirings"] += len(weights)
    print(dict(sorted(totals.items())))
    assert totals == dict(pairs=14640, sets=166980, missed=25520, orders_times_t=4948970,
                          trees=26486, free=8946, wirings=46233)


if __name__ == "__main__":
    main()
