"""Verify both gap counterexamples by exact integer arithmetic on 3x3 matrices.
Enumerate the off-diagonal parts of every optimal spanning tree basis.
Entries are in hundredths. Use Python 3 without -O.
"""
from itertools import permutations, combinations
from fractions import Fraction as F
from math import factorial
assert __debug__


def report(cost):
    vertices = range(3)
    totals = [sum(cost[i][p[i]] for i in vertices) for p in permutations(vertices)]
    gap = min(totals[1:]) - totals[0]
    assert gap > 0
    arcs = [(i, j) for i in vertices for j in vertices if i != j]
    minima = []
    tree_count = 0
    print("Costs in hundredths", cost)
    print("Totals in lexicographic order", totals, "gap", gap)
    for S in combinations(arcs, 2):
        q = {0: 0}
        for _ in range(2):
            for i, j in S:
                increment = cost[i][j] - cost[i][i]
                if i in q and j not in q:
                    q[j] = q[i] + increment
                if j in q and i not in q:
                    q[i] = q[j] - increment
        if len(q) < 3:
            continue
        tree_count += 1
        slack = {(i,j): cost[i][j] - cost[i][i] + q[i] - q[j] for i,j in arcs}
        assert all(slack[e] == 0 for e in S)
        if min(slack.values()) < 0:
            continue
        minimum = min(slack[e] for e in arcs if e not in S)
        minima.append(minimum)
        print("Basis arcs", tuple((i+1,j+1) for i,j in S),
              "potentials", tuple(q[i] for i in vertices), "min slack", minimum)
    assert tree_count == 12
    assert minima and max(minima) < gap
    return totals, gap, minima


totals, gap, minima = report([[10,11,10],[80,10,10],[80,80,10]])
assert gap == 70 and 1 in minima
totals, gap, minima = report([[14,60,31],[55,38,83],[81,47,8]])
assert totals == [60,144,123,224,133,150]
assert gap == 63 and sorted(minima) == [10,10,11,17]
assert max(totals[j]-totals[0] for j in (1,2,5)) < 2*gap
# Integrating 2-a-exp(a) up to 9/20. Upper-bound the exponential
# tail by a geometric series, using exact rational arithmetic.
z = F(9,20)
exp_upper = sum(z**j / factorial(j) for j in range(12))
exp_upper += (z**12 / factorial(12)) / (1-z/13)
lower = 2*z-z*z/2-(exp_upper-1)
assert lower > F(23,100)
print("Integral exceeds", lower, "(about", float(lower), ")")
print("PASS. The inequalities of the probability argument require hand verification.")
