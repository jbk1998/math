"""Exact rational checks for the simulation-free bounds.
The exponential clock on the grid has tail 1/2 per tick.
"""
from fractions import Fraction as F
from math import factorial
from random import Random
from itertools import product
assert __debug__
def expupper(x):
    assert 0<=x<5
    return sum(x**i/factorial(i) for i in range(32))+x**32/factorial(32)/(1-x/33)
n=10000
for m,a,lo,hi in [(500,930,2995,113),(1000,610,5991,239)]:
    H=n-m-1+F(5,2)
    def J(x):
        assert 0<=x<1
        return 1+x/2+x*x/(3*(1-x))
    W=F(m,n)*J(F(2*m,n))+(m-1)/H*J(a/H)*J((m-1)/(H-a))
    assert W+F(3,a)<F(hi,1000)
    s=F(lo,10**8)*n/m
    assert expupper((n-1)*s/2+n*s*s/8)<20
    print(m,'quantile lower and upper rounded out',lo/10**8,hi/1000)
assert sum(F(3**i,factorial(i)) for i in range(12))>20
for tol,prob in [(F(1,10),F(737,1000)),(F(224,1000),F(95,100))]:
    v=2*tol*F(532831236,10**9)*F(1,20)**2
    assert expupper((n+1)*v/2+n*v*v/8)*(1-prob)<1
    print('probability <',float(prob),'at half-width',float(tol))
# All 4-vertex rooted increasing trees and 12 seeded patterns of
# deterministic shifts. Enumerate every clock on the truncated grid.
rng=Random(7229); cap=2; nodes=4; steps=range(cap+1)
tests=patterns=0;exact=0;strict=0
for pp in product(*[range(i) for i in range(1,nodes)]):
    p=[None]+list(pp);arcs=[]
    for z in range(1,nodes):
        v=z;trail=1<<v
        while v:
            v=p[v];trail|=1<<v
            arcs.append((v,trail))
    for it in range(12):
        shift=[rng.randrange(2) if it else 0 for _ in arcs]
        def zero():
            return [[F(k==0) for t in steps] for k in range(nodes+1)]
        def solve(v):
            a=zero()
            for w in range(v+1,nodes):
                if p[w]!=v: continue
                b=solve(w);d=zero()
                for k in range(1,nodes+1):
                    for j in steps:
                        d[k][j]=max(sum((a[i][t]-(a[i][t-1] if t else 0))*b[k-i][j-t] for t in range(j+1)) for i in range(k+1))
                a=d
            for k in range(1,nodes+1):
                for j in steps:
                    l=sum(max(j-shift[i],0) for i,(u,mask) in enumerate(arcs) if v==u and mask.bit_count()>=k)
                    a[k][j]=1-(1-a[k][j])*F(1,2)**l
            return a
        h=solve(0); tot=zero()
        for ticks in product(range(1,cap+2), repeat=len(arcs)):
            pr=F(1,2)**sum(min(t,cap) for t in ticks)
            families=[(0,0)]
            for ((_,mask),t,sh) in zip(arcs,ticks,shift):
                families += [(used|mask,j+t+sh) for used,j in families if not used&mask and j+t+sh<=cap]
            for j in steps:
                most=max(mask.bit_count() for mask,cost in families if cost<=j)
                for k in range(1,most+1):tot[k][j]+=pr
            patterns+=1
        for k in range(1,nodes+1):
            for j in steps:
                assert 0<=h[k][j]<=tot[k][j]<=1
                tests+=1;exact+=h[k][j]==tot[k][j];strict+=h[k][j]<tot[k][j]
print(patterns,'grid realizations',tests,'CDF comparisons',exact,'equal',strict,'strict')
