"""Finite checks for Thermal geometry and counts in random assignment."""
from fractions import Fraction as Q
from itertools import permutations, product

if not __debug__:
    raise SystemExit("Assertions must be enabled: omit -O and -OO.")


def coefficients():
    # After u=F(x), integrate u and u(2u-1) on [0,1].
    second = Q(1, 2)
    third = 2 * Q(1, 3) - second
    # In 2a + D, in units of zeta(2) and zeta(3) respectively.
    quadratic = -2 * second / 2 + Q(1, 2)
    cubic = -2 * 2 * third / 6
    assert quadratic == 0 and cubic == -Q(1, 9)
    c = -cubic
    # At v^3=2c both tilt bounds equal 3v/2. Cube to avoid rounding.
    count_cube = Q(3, 2) ** 3 * 2 * c
    assert count_cube == Q(3, 4)
    # n=2^k, u^2=k/n (unit budget multiplier); N=n/2.
    for k in range(1, 51):
        n = 2 ** k
        u2 = Q(k, n)
        assert n * u2 == k and (n // 2) * u2 == Q(k, 2)
    print(f"quadratic={quadratic} cubic={cubic} count_cube={count_cube}")


def jump_cycles(parent, perm):
    """Walk the permutation itself. Store jump arcs and incoming climb lengths."""
    unseen = set(range(len(perm)))
    while unseen:
        cycle = []
        i = min(unseen)
        while i in unseen:
            unseen.remove(i)
            cycle.append(i)
            i = perm[i]
        if len(cycle) == 1:
            continue
        cuts = [k for k, v in enumerate(cycle) if perm[v] != parent[v]]
        assert cuts
        yield [((cycle[k], perm[cycle[k]]), (k - cuts[j-1]) % len(cycle) or len(cycle))
               for j, k in enumerate(cuts)]


def encode(cycles, anchors):
    # One run after each anchor; no name for the next anchor.
    runs = {}
    free = []
    for cycle in cycles:
        start = next((i for i, (arc, _) in enumerate(cycle) if arc in anchors), None)
        if start is None:
            free.append([(head, length) for (_, head), length in cycle])
        else:
            for arc, length in cycle[start:] + cycle[:start]:
                if arc in anchors:
                    run = runs[arc] = []
                else:
                    run.append((arc[1], length))
    return [runs[a] for a in sorted(anchors)], free


def decode(parent, anchors, code):
    """Reconstruct all jumps from heads and lengths, then apply first-tail."""
    runs, free = code
    jumps = dict(anchors)
    starts = [(a[1], run) for a, run in zip(sorted(anchors), runs, strict=True)]
    starts.extend((run[-1][0], run) for run in free)
    for prev, run in starts:
        for head, length in run:
            tail = prev
            for _ in range(length - 1):
                tail = parent[tail]
                assert tail >= 0
            assert tail not in jumps
            jumps[tail] = head
            prev = head
    out = list(range(len(parent)))
    for tail, head in jumps.items():
        out[tail] = head
        while head not in jumps:
            assert parent[head] >= 0
            out[head] = parent[head]
            head = parent[head]
    return tuple(out)


def check_trees():
    trees = cases = marked = 0
    n = 6
    for parents in product(*(range(i) for i in range(1, n))):
        parent = (-1,) + parents
        trees += 1
        for perm in permutations(range(n)):
            cases += 1
            cycles = list(jump_cycles(parent, perm))
            arcs = [arc for cycle in cycles for arc, _ in cycle]
            assert set(arcs) == {(i, j) for i, j in enumerate(perm)
                                 if i != j and parent[i] != j}
            for mask in range(1 << len(arcs)):
                anchors = {a for i, a in enumerate(arcs) if mask & (1 << i)}
                code = encode(cycles, anchors)
                assert decode(parent, anchors, code) == perm
                marked += 1
    assert (trees, cases, marked) == (120, 86400, 2047952)
    print(f"trees={trees} permutations={cases} anchor_cases={marked}")


if __name__ == "__main__":
    coefficients()
    check_trees()
    print("PASS")
