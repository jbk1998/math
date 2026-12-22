"""Finite list checks for §§5.3 and 5.7, conditional on disjoint routes."""

from itertools import combinations, pairwise, permutations, product


def compositions(total, parts):
    """Weak compositions in interval order."""
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in compositions(total - first, parts - 1):
            yield (first, *rest)


def candidate(next_failure, counts):
    """Failures are labels 0,...,k-1. Interior labels follow path order."""
    k = len(counts)
    lengths = [5 * c if c else int(i == next_failure[i]) for i, c in enumerate(counts)]
    lengths[max(i for i, c in enumerate(counts) if c)] += 6 * k

    # Reproduce the allocation from capacities alone (q_0 = 5, ell = 1).
    capacity = [m // 5 for m in lengths]
    assert sum(capacity) > k
    allocation = [int(q > 0) for q in capacity]
    for i, q in enumerate(capacity):
        allocation[i] += min(q - allocation[i], k - sum(allocation))
    assert tuple(allocation) == counts

    old = [None] * (k + sum(lengths))
    lists, protected = [], []
    start = k
    for f, g in enumerate(next_failure):
        stop = start + lengths[f]
        path = [f, *range(start, stop), g]
        for u, v in pairwise(path):
            old[u] = v
        if allocation[f] == 0:
            protected.extend(pairwise(path))  # Includes consecutive failures.
        else:
            protected.extend([(f, start), (stop - 1, g)])
            for j in range(allocation[f]):
                first = start + 5 * j
                last = stop - 1 if j == allocation[f] - 1 else first + 4
                lists.append((first, last))
                if j:
                    protected.append((first - 1, first))  # Inter-list edge.
        start = stop
    assert sorted(old) == list(range(len(old)))
    assert all(u != v for u, v in enumerate(old))
    return old, lists, protected


def wirings(next_failure, counts):
    k = len(counts)
    old, lists, protected = candidate(next_failure, counts)
    n = len(old)
    options = [[(a, b), (a, a + 1), (b - 1, b)] for a, b in lists]
    checked = 0
    for t in range(1, k + 1):
        if 4 * (k - t) >= 2 * k:
            continue
        rows = list(range(n + 2 * t))
        for opened in combinations(range(k), t):
            for cuts in product(*(options[i] for i in opened)):
                # Exit i and feeder j have fresh labels n+i and n+t+j.
                plan = old.copy()
                for i, (source, landing) in enumerate(cuts):
                    plan[source] = n + i
                    plan[source + 1:landing] = range(source + 1, landing)
                plan.extend([None] * t)
                plan.extend(landing for _, landing in cuts)

                # Only exits vary with the bijection. Check all old rows once.
                assert all(plan[u] == v for u, v in protected)
                for j, (a, b) in enumerate(lists):
                    if j not in opened:
                        assert plan[a:b + 1] == old[a:b + 1]
                        continue
                    s, d = cuts[opened.index(j)]
                    assert a <= s < d <= b
                    assert plan[a:s] == old[a:s] and plan[d:b + 1] == old[d:b + 1]
                    assert all(plan[u] == u for u in range(s + 1, d))
                for matching in permutations(range(n + t, n + 2 * t)):
                    plan[n:n + t] = matching
                    assert sorted(plan) == rows  # One successor and predecessor each.
                    assert all(plan[f] != f for f in range(k))
                    checked += 1
    return checked


def run_bounds(k):
    # Last component is slack: both run totals are strictly below k.
    runs = [v[:-1] for v in compositions(k - 1, k + 1)]
    checked = 0
    for ell in (1, 2):
        length = 5 * ell + ell - 1  # Five blocks and maximal remainder.
        for initial, terminal in product(runs, repeat=2):
            opened = retained = 0
            for a, b in zip(initial, terminal):
                # Maximize retention: launch last in the first good block,
                # land first in the last good block. Otherwise keep it all.
                launch = (a + 1) * ell - 1
                landing = (4 - b) * ell
                if launch < landing:
                    opened += 1
                    kept = launch + 1 + length - landing
                else:
                    kept = length
                assert kept <= (a + b + 3) * ell
                retained += kept
            assert 4 * (k - opened) <= sum(initial) + sum(terminal) < 2 * k
            assert 2 * opened > k and retained <= 5 * k * ell
            checked += 1
    return checked


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    total = sum(wirings(p, c) for k in range(1, 5)
                for p in permutations(range(k)) for c in compositions(k, k))
    pairs = sum(run_bounds(k) for k in range(1, 7))
    assert (total, pairs) == (2190351, 461310)
    print(f"lists: {total} wirings, {pairs} run-vector pairs")
