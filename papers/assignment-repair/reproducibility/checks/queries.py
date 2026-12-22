"""Exact checks of stopped packets, tilted permutations and cycle counting."""
from collections import Counter
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial, lcm, prod


def determinant(a):
    n = len(a)
    return sum((-1)**sum(p[i] > p[j] for i in range(n) for j in range(i+1, n))
               * prod(a[i][p[i]] for i in range(n)) for p in permutations(range(n)))


def next_query(free, history):
    """Restart or stop using both the last observed prefix and its parent."""
    if not free:
        return None
    if not history:
        return min(free)
    i, length, head = history[-1]
    if head in free and (i+length) % 2:
        return head
    if length % 2 == 0 and head not in free:
        return None
    return sorted(free)[(length + head) % len(free)]


def is_tree(root, parent):
    for v in range(len(parent)):
        for _ in parent:
            if v == root:
                break
            v = parent[v]
        else:
            return False
    return True


def shift_transform(n, r, j, rate):
    """Mean exp(-lambda*shift) given prefix length r; j zero-based, rate=n*lambda."""
    if j < r:
        return Fr(1)
    # On this prefix interval x=exp(-r*excess_payment/n) is uniform
    # on [a,1]. Integrate x^(-rate/r) and include the gap to j.
    a = Fr(n-r, n+1-r)
    power = rate//r
    assert power*r == rate and power > 1
    gap = prod(Fr(n-s, n+1-s)**(rate//s) for s in range(r, j+1))
    return gap * (a**(1-power)-1) / ((power-1)*(1-a))


def check_tilts(q, mu, patterns, jumps, rate, scale):
    """Check (5) even before summing over the choice of forced parent arrows."""
    n = len(q)
    rows = range(n)
    paid = [[sum(jumps[r, j] for r in range(i+1, n+1))/(n-i)
             for j in rows] for i in rows]
    bound = n*max(row[0] for row in q)/mu
    weights = Counter()
    tested = 0
    for pi, hist in patterns.items():
        moved = [i for i in rows if pi[i] != i]
        assert hist[frozenset(moved)] == (0 if moved else scale)  # no all-parent cycle
        for flags in product((False, True), repeat=len(moved)):
            forced = frozenset(i for i, keep in zip(moved, flags) if keep)
            # Dropping off-tree restrictions admits additional trees. On
            # each extra parent arc the shift is zero but charge a clock.
            relaxed = sum(value/(1+rate)**len(extra-forced)
                          for extra, value in hist.items() if forced <= extra)
            rhs = prod(q[i][pi[i]] if i in forced else paid[i][pi[i]] for i in moved)
            assert hist[forced] <= relaxed <= scale*bound*rhs
            tested += 1
        weights[len(moved)] += prod(q[i][pi[i]]+paid[i][pi[i]] for i in moved)

    # Even with the exact clock factor (not the larger 1/rate), the
    # relaxed exponential series dominates the distinct permutation sum.
    matrix = [[q[i][j]+paid[i][j] for j in rows] for i in rows]
    power = matrix
    trace = [0, 0]
    coeff = [Fr(1), Fr(0)]
    for m in range(2, n+1):
        power = [[sum(power[i][k]*matrix[k][j] for k in rows)
                  for j in rows] for i in rows]
        trace.append(sum(power[i][i] for i in rows))
        coeff.append(sum(trace[h]*coeff[m-h] for h in range(2, m+1))/m)
        assert 0 < weights[m] <= coeff[m]
    print("tilt:", n, "ranks,", tested, "patterns,", n-1, "cycle coefficients")


def experiment(n):
    rows = range(n)
    choices = [range(i+1, n+1) for i in rows]
    # Synthetic w_i=(n-i)/n in zero-based ranks, so prefixes uniform i+1,...,n.
    unit = lcm(*range(1, n+1))**n
    scale = factorial(n)*unit
    masks = [frozenset(a) for size in (1, 2) for a in combinations(rows, size)]
    exact = {a: Counter() for a in masks}
    stats = Counter()
    # A second oracle on the four-rank square. Each eligible tree is
    # scored by its actual parent steps and integrated jump clocks.
    patterns = {pi: Counter() for pi in permutations(rows)} if n == 4 else {}
    rate = lcm(*range(1, n+1))
    jumps = {(r, j): shift_transform(n, r, j, rate)/(1+rate)
             for r in range(1, n+1) for j in rows} if patterns else {}
    for lengths in product(*choices):
        mass = n*unit//prod(lengths)
        tree_count = 0
        for root in rows:
            parents = [range(k) if i != root else (root,) for i, k in enumerate(lengths)]
            for parent in product(*parents):
                if not is_tree(root, parent):
                    continue
                tree_count += 1
                for pi, hist in patterns.items():
                    free_arcs = frozenset(i for i in rows if i != root and parent[i] == pi[i])
                    prices = (jumps[lengths[i], pi[i]] for i in rows
                              if pi[i] != i and i not in free_arcs)
                    hist[free_arcs] += mass*prod(prices, start=Fr(1))
                for a in masks:
                    if root not in a:
                        continue
                    free = set(rows) - a
                    history = []
                    while (i := next_query(free, history)) is not None:
                        history.append((i, lengths[i], parent[i]))
                        free.remove(i)
                    exact[a][tuple(history)] += mass
        assert tree_count*n == prod(lengths)
        stats["rooted_trees"] += tree_count

    q = [[sum(Fr(1, k) for k in choices[i] if j < k) / len(choices[i])
          for j in rows] for i in rows]
    mu = sum(Fr(n-j, n*n) for j in rows)
    assert all(sum(row) == 1 for row in q)
    if patterns:
        check_tilts(q, mu, patterns, jumps, rate, scale)

    @lru_cache(None)
    def cofactors(forced):
        terminals = [i for i in rows if forced[i] < 0]
        sinks = []
        for v in rows:
            for _ in rows:
                if forced[v] < 0:
                    break
                v = forced[v]
            else:
                return None  # already a directed cycle
            sinks.append(v)
        p = {(i, j): sum(q[i][s] for s in rows if sinks[s] == j)
             for i in terminals for j in terminals}
        tau = {}
        for root in terminals:
            rest = [i for i in terminals if i != root]
            tau[root] = determinant([[int(i == j)-p[i, j] for j in rest] for i in rest])
        assert sum(tau.values()) <= 1/mu
        assert all(tau[i] <= sum(q[j][0] for j in rows if sinks[j] == i)/mu
                   for i in terminals)
        return tau

    def compare(a, free, history, prob):
        i = next_query(free, history)
        if i is not None:
            return sum(compare(a, free-{i}, history+((i, k, j),), prob/(len(choices[i])*k))
                       for k in choices[i] for j in range(k))
        forced = [-1]*n
        for r, _, parent in history:
            forced[r] = parent
        tau = cofactors(tuple(forced))
        factor = 0 if tau is None else sum(n*q[r][0]*tau[r] for r in a)
        assert factor <= max(n*q[r][0] for r in a)/mu
        assert prob*factor == Fr(exact[a].pop(history, 0), scale)
        stats["histories"] += 1
        stats["forced_cycle"] += tau is None
        stats["early_stop"] += bool(free)
        stats["positive"] += factor > 0
        return prob*factor

    for size in (1, 2):
        subset = [a for a in masks if len(a) == size]
        total = sum(compare(a, set(rows)-a, (), Fr(1)) for a in subset)
        # Check the n/|A| identity only after averaging masks.
        assert total * n == size * len(subset)
    assert not any(exact.values())
    assert min(stats.values()) > 0
    return dict(sorted(stats.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for size in (4, 5):
        print(size, experiment(size))
