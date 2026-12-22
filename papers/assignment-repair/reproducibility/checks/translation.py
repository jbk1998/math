"""Finite exact tests of the raises and the weighted forest count. No limit test."""
from collections import Counter
from fractions import Fraction as Fr
from itertools import combinations, permutations, product
from math import prod

if not __debug__:
    raise RuntimeError("assertions must be enabled")

counts = Counter()


def raises(n, mask):
    rows = range(n)
    unit = 1 << (n*n+1)
    costs = [unit*(1+b)+(1 << i) for i, b in enumerate(mask)]
    perms = list(permutations(rows))
    opt = min(perms, key=lambda p: sum(costs[n*i+p[i]] for i in rows))
    # Aligned difference costs; only cycles, not individual arcs, need be positive.
    x = [[costs[n*i+opt[j]]-costs[n*i+opt[i]] for j in rows] for i in rows]
    d = [r.copy() for r in x]
    for a, i, j in product(rows, repeat=3):
        d[i][j] = min(d[i][j], d[i][a]+d[a][j])
    plans = [(sum(x[i][p[i]] for i in rows),
              frozenset(i for i in rows if p[i] != i)) for p in perms]
    quote = [min(c for c, s in plans if i in s) for i in rows]
    counts["arrays"] += 1
    for k in range(1, n+1):
        for failures in combinations(rows, k):
            f = frozenset(failures)
            legal = min(c for c, s in plans if s >= f)
            q = sum(quote[i] for i in f)
            counts["unsafe_full_quotes"] += int(legal < q)
            for root in rows:
                def weight(i, j):
                    if i == j:
                        return 0
                    return max(0, quote[j]-d[i][j]-d[j][root]+d[i][root])

                w = max(sum(weight(i, j) for i, j in zip(failures, perm))
                        for perm in permutations(failures))
                left, right = {}, {}
                ranked = sorted(((weight(i, j), i, j) for i in f for j in f), reverse=True)
                for v, i, j in ranked:
                    if v and i not in left and j not in right:
                        left[i] = right[j] = v
                charge = [left.get(i, 0)+right.get(i, 0) for i in rows]
                assert all(left.get(i, 0)+right.get(j, 0) >= weight(i, j)
                           for i in f for j in f)
                t = [max(0, quote[i]-charge[i]) if i in f else 0 for i in rows]
                assert sum(t) >= q-2*w
                counts["zeroed"] += int(any(not t[i] for i in f))
                # Check the entire upper corner; use a strict interior shift separately.
                z = [max(0, a-1) for a in t]
                shifted = []
                for c, s in plans:
                    assert c >= sum(t[i] for i in s)
                    new = c-sum(z[i] for i in s)
                    assert (new > 0) == bool(s)
                    if s >= f:
                        assert new == c-sum(z)
                        shifted.append(new)
                assert min(shifted) == legal-sum(z)
                counts["rooted_samples"] += 1


def reaches_root(n, parent, root):
    for i in range(n):
        v = i
        for _ in range(n):
            if v == root:
                break
            v = parent[v]
        else:
            return False
    return True


def determinant(a):
    size = len(a)
    return sum((-1)**sum(p[i] > p[j] for i in range(size) for j in range(i+1, size))
               * prod(a[i][p[i]] for i in range(size))
               for p in permutations(range(size)))


def forests():
    # Uniform prefix lengths here are synthetic. At fixed lengths we use
    # the actual tree weight; also check the average with endpoint marks.
    n = 4
    rows = range(n)
    support, ends = {0, 2, 3}, {2, 3}
    choices = [range(i+1, n+1) for i in rows]
    total_vectors = prod(map(len, choices))
    for tilt in (False, True):
        def mark(i, k):
            return Fr(k, n) if tilt and i in ends else Fr(1)

        exact = Counter()
        for lengths in product(*choices):
            pairs = 0
            mass = Fr(n, prod(lengths)*total_vectors)
            factor = prod(mark(i, lengths[i]) for i in rows)
            for root in rows:
                possible = [range(lengths[i]) if i != root else [root] for i in rows]
                for parent in product(*possible):
                    if not reaches_root(n, parent, root):
                        continue
                    pairs += 1
                    if root in ends and parent[0] == 2:
                        exact[None] += mass*factor*Fr(n, len(support))
                        exact[parent[1]] += mass*factor*Fr(n, len(support))
            assert n*pairs == prod(lengths)
            counts["prefix_vectors"] += 1
        prob = [sum(mark(i, k) for k in choices[i])/len(choices[i]) for i in rows]
        q = [[sum(mark(i, k)/k for k in choices[i] if j < k)
              / (len(choices[i])*prob[i]) for j in rows] for i in rows]
        for target in [None, 0, 2, 3]:
            forced = {0: 2}
            if target is not None:
                forced[1] = target
            terminals = sorted(set(rows)-forced.keys())

            def sink(x):
                while x in forced:
                    x = forced[x]
                return x

            matrix = {(a, b): sum(q[a][i] for i in rows if sink(i) == b)
                      for a in terminals for b in terminals}
            root_weight = 0
            for root in ends:
                rest = [x for x in terminals if x != root]
                cofactor = determinant([[int(a == b)-matrix[a, b] for b in rest]
                                         for a in rest])
                root_weight += n*q[root][0]*cofactor
            contracted = (Fr(n, len(support))*prod(prob)*root_weight
                          * prod(q[i][j] for i, j in forced.items()))
            assert contracted == exact[target] > 0
            counts["weighted_completions"] += 1
        assert sum(exact[x] for x in rows) == exact[None]


if __name__ == "__main__":
    for size in (2, 3):
        for bits in product((0, 1), repeat=size*size):
            raises(size, bits)
    forests()
    assert min(counts.values()) > 0
    print(dict(sorted(counts.items())))
