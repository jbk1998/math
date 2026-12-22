"""Finite checks for the counting and graph arguments of Appendix P.

Enumerate all underlying wirings through seven climbs. Check that simple
cycle counts lift through two-row paths, with fixed points at the block
level permitted. Check pruning and long paths on
graphs with a known directed cut property. These are stress tests only.
"""
from itertools import permutations, product, combinations
from math import prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def cycles(perm):
    remaining = set(range(len(perm)))
    n = 0
    while remaining:
        i = min(remaining)
        while i in remaining:
            remaining.remove(i)
            i = perm[i]
        n += 1
    return n


def wires():
    total = 0
    for k in range(1,8):
        poly = [0]*(k+1)
        breaks = list(range(0,2*k+1,2))
        for w in permutations(range(k)):
            c = cycles(w)
            poly[c] += 1
            # All nonempty paths preserve component count under contraction.
            # Two-row paths keep all block-level loops nontrivial when lifted.
            lift = []
            for j in range(k):
                lift.extend([breaks[j]+1,breaks[w[j]]])
            assert cycles(lift)==c
            total += 1
        for z in range(1,k+2):
            assert sum(v*z**i for i,v in enumerate(poly))==prod(range(z,z+k))
    return total


def graph_test():
    # Every two disjoint pairs have an edge in the prescribed direction.
    # A missing self-loop is irrelevant, so test common misses off each pair.
    n,H=32,2
    V=set(range(n))
    graph={i:V-{i}-{(i+d)%n for d in (1,2,4,8,16)} for i in V}
    assert all(len(V-{i,j}-graph[i]-graph[j])<H for i,j in combinations(V,2))
    graphs=[graph,{i:{j for j in V if i in graph[j]} for i in V}]
    tests=0
    for G in graphs:
        for start,step in product(range(n),range(1,n,2)):
            order=[(start+j*step)%n for j in range(n)]
            for size in (12,16,25,32):
                unseen=set(order[:size])
                stack=[]
                popped=set()
                while len(popped)<H:
                    v=next((j for j in order if j in unseen and
                            (not stack or j in G[stack[-1]])),None)
                    if v is None:
                        popped.add(stack.pop())
                    else:
                        unseen.remove(v)
                        stack.append(v)
                assert len(unseen)<H
                assert any(v in G[u] for u in stack[-H:] for v in stack[:H])
                assert len(stack)-2*H+2>=size-4*H
                tests+=1
    return tests


def prune_test():
    # Adversarial directed graph, one sink and one source. Any two disjoint
    # pairs are linked, even through pruning. Exercise both directions.
    V=set(range(32))
    G={i:V-{i,1} if i else set() for i in V}
    assert all(len(V-{i,j}-G[i]-G[j])<2 for i,j in combinations(V,2))
    S=set(V)
    while True:
        cut=None
        for k in (1,2):
            for group in combinations(sorted(S),k):
                rest=S-set(group)
                if len(rest.intersection(set.union(*(G[i] for i in group))))<k or sum(
                        bool(G[i].intersection(group)) for i in rest)<k:
                    cut=group
                    break
            if cut:break
        if not cut:break
        S-=set(cut)
        assert len(S)>len(V)-6
    assert S==V-{0,1}


if __name__=='__main__':
    print("wirings",wires(),"directed DFS stacks",graph_test())
    prune_test()
    print("PASS integer cycle identities, two cut directions and pruning example")
