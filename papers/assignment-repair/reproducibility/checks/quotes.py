"""Exhaustive finite sign and normalization checks. Not an asymptotic test."""
from collections import Counter
from itertools import combinations, permutations, product

counts = Counter()


def check_matrix(n, bits):
    rows = range(n)
    cells = range(n*n)
    perm = list(permutations(rows))
    # Two old prices per cell plus one of three test prices. Distinct low
    # bits give exact tie breaking, strictly smaller in total than one unit.
    unit = 1 << (5*n*n)
    w = [unit*(2+2*bits[e]) + (1 << e) for e in cells]
    second = [unit*(4+2*bits[e]) + (1 << (e+n*n)) for e in cells]

    def plans(x, p):
        return sum(x[n*i+p[i]] for i in rows)

    cost, opt = min((plans(w, p), p) for p in perm)
    winners = [n*i+opt[i] for i in rows]
    G = [min(plans(w, p) for p in perm if p[i] != opt[i])-cost for i in rows]

    def minimum(skip=(), add=None, with_winners=False):
        # The assignment after a set of first atoms disappears. An added
        # atom is available even if the old atom in its cell disappeared.
        x = w.copy()
        for e in skip:
            x[e] = second[e]
        if add:
            e, z = add
            x[e] = min(z, x[e])
        answer, chosen = min((plans(x, p), p) for p in perm)
        if with_winners:
            return answer, {n*i+chosen[i] for i in rows if x[n*i+chosen[i]] == w[n*i+chosen[i]]}
        return answer

    removed = [minimum([e]) for e in cells]
    a = [removed[e]-cost for e in winners]
    assert all(a[i] == min(G[i], second[e]-w[e]) for i, e in enumerate(winners))
    A = sum(a)
    # Shortest uncentered distances with winning columns aligned.
    dist = [[w[n*i+opt[j]]-w[winners[i]] for j in rows] for i in rows]
    for m, i, j in product(rows, repeat=3):
        dist[i][j] = min(dist[i][j], dist[i][m]+dist[m][j])

    for i, j in combinations(rows, 2):
        twice = minimum([winners[i], winners[j]])-cost
        disc = a[i]+a[j]-twice
        if disc > 0:
            assert twice >= dist[i][j]+dist[j][i]
            counts["strict_double_discount"] += 1
        counts["double"] += 1

    for v, h in product(rows, repeat=2):
        e = n*v+opt[h]
        minor = min(plans(w, p)-w[e] for p in perm if p[v] == opt[h])
        alpha = w[winners[v]]-dist[h][v]
        assert cost-minor == alpha
        for r in range(3):
            z = (1+2*r)*unit + (1 << ((2+r)*n*n+e))
            plus, retained = minimum(add=(e, z), with_winners=True)
            gain = cost-plus
            assert gain == max(0, alpha-z)
            after = [minimum([f], (e, z)) for f in cells]
            new_A = gain+sum(after[f]-plus for f in retained)
            assert sum(removed[f]-after[f]-gain for f in cells) == gain-(new_A-A)
            for j, f in enumerate(winners):
                d = dist[h][j]+dist[j][v]-dist[h][v]
                drop = a[j]-(after[f]-plus)
                assert drop <= max(0, a[j]-d-max(0, z-alpha))
                counts["loss_tests"] += 1
                counts["strict_loss"] += int(drop > 0)
            counts["insertions"] += 1
    counts["arrays"] += 1


def check_shells():
    # Simpson on each quadratic piece, multiplied by 24 to stay integral.
    for m, t, c in product(range(7), repeat=3):
        for a, u in product(range(m+1), range(t+1)):
            def integrand(z, in_shell):
                j = min(2*a, max(0, 2*m-z))
                k = min(2*u, max(0, 2*t-z))
                return (8*(j*min(2*c, j)+k*min(2*c, k))
                        - int(in_shell)*z*min(2*c, k))
            # Work with twice the price and clip; integer breakpoints
            # in the undoubled variable. Use one-sided endpoints.
            value = 0
            for i in range(max(m, t)):
                shell = m-a <= i < m
                value += sum(w*integrand(2*i+j, shell)
                             for j, w in enumerate((1, 4, 1)))
            assert value >= 0
            counts["shells"] += 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    for size in (2, 3):
        for mask in product((0, 1), repeat=size*size):
            check_matrix(size, mask)
    check_shells()
    print(dict(sorted(counts.items())))
