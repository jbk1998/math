"""Small exact tests of the tree, price, hull and gap identities. Python standard library."""
from fractions import Fraction as F
from itertools import product,permutations
from math import prod
from random import Random
from collections import defaultdict
if not __debug__:raise SystemExit("Keep assertions enabled")
def det(rows):
    a=[list(row) for row in rows]
    d=F(1)
    for j in range(len(a)):
        i=next((i for i in range(j,len(a)) if a[i][j]),None)
        if i is None:return 0
        if i!=j:a[i],a[j]=a[j],a[i];d=-d
        d*=a[j][j]
        for i in range(j+1,len(a)):
            r=F(a[i][j],a[j][j])
            if r:
                for k in range(j,len(a)):a[i][k]-=r*a[j][k]
    return d
def trees(n):
    V=range(n)
    # Independent, deliberately unequal prefix laws. All labels below are zero based.
    law=[{j:F(i+j+2,sum(i+t+2 for t in range(i+1,n+1))) for j in range(i+1,n+1)} for i in V]
    got=defaultdict(F)
    pairs=0
    for k in product(*law):
        w=prod(law[i][k[i]] for i in V)
        local=0
        for root in V:
            choices=[[-1] if i==root else [x for x in range(k[i]) if i!=x] for i in V]
            for T in product(*choices):
                paths=[]
                for start in V:
                    x=start; p=[]
                    while x!=-1 and x not in p:p.append(x);x=T[x]
                    if x!=-1:break
                    paths.append(p)
                if len(paths)<n:continue
                local+=1
                for p in paths:
                    for j in range(1,len(p)):
                        if k[p[j]]>p[0]:got[tuple(p[:j+1])]+=w*F(n,prod(k))
        assert local*n==prod(k)
        pairs+=local
    paths=0
    for m in range(2,n+1):
        for p in permutations(V,m):
            u,v=p[0],p[-1]
            eligible=sum(prob for j,prob in law[v].items() if j>u)
            Q=[[sum(prob/j for j,prob in law[i].items() if j>t and (i!=v or j>u))/(eligible if i==v else 1) for t in V] for i in V]
            A=[[int(i==j)-Q[i][j]+Q[i][0] for j in V] for i in V]
            assert det(A)==1
            z=eligible
            for i,j in zip(p,p[1:]):
                z*=Q[i][j]
                A[i]=[int(i==t)-int(j==t) for t in V]
            assert got[p]==z*det(A)
            paths+=1
    print(n,'tree/prefix pairs',pairs,'ordered paths checked',paths)
def finite(n):
    V=range(n); P=list(permutations(V)); rng=Random(790+n)
    cases=0
    while cases<24:
        v=rng.sample(range(1,10**7),n*n); a=[v[i*n:i*n+n] for i in V]
        c=sorted((sum(a[i][p[i]] for i in V),p) for p in P)
        base,o=c[0];gap=c[1][0]-base
        if not gap:continue
        costs=[(sum(i!=j for i,j in zip(p,o)),e-base) for e,p in c]
        # Directed cycle minimum by Floyd-Warshall return paths.
        C=[[a[i][o[j]]-a[i][o[i]] for j in V] for i in V]
        d=[r[:] for r in C]
        for k in V:
            for i in V:
                for j in V:d[i][j]=min(d[i][j],d[i][k]+d[k][j])
        assert gap==min(C[i][j]+d[j][i] for i in V for j in V if i!=j)
        # Quota ratio and the threshold for each newly admissible edge.
        Fd=[min(r for m,r in costs if m>=j) for j in range(n+1)]
        assert Fd[1]==gap and min(F(Fd[j],j) for j in range(1,n+1))==min(F(r,m) for m,r in costs if m)
        for i in V:
            for j in V:
                if j==o[i]:continue
                A=min(y-a[i][j] for y,p in c if p[i]==j)
                B=min(y for y,p in c if p[i]!=j)
                assert B==base and a[i][j]+A-B>=gap
        # Lower convex envelope by mixtures, versus maximizing over all line crossings.
        support={m:min(r for l,r in costs if l==m) for m in range(n+1) if m!=1}
        prices={F(0)}|{F(v-w,j-i) for j,v in support.items() for i,w in support.items() if j>i and v>=w}
        for k in range(n+1):
            lp=min([v for j,v in support.items() if j>=k]+
                   [F((j-k)*w+(k-i)*v,j-i) for j,v in support.items() for i,w in support.items() if i<k<j])
            dual=max(min(v+s*(k-j) for j,v in support.items()) for s in prices)
            assert lp==dual<=Fd[k]
        cases+=1
    print(n,cases,'matrices',len(P),'permutations each')
for n in range(2,6):trees(n)
for n in range(2,8):finite(n)
assert F(22,7)**2/(6*F("0.0033")*F("0.55")**3)<3000
print("PASS including the arithmetic for 3000. Finite examples only.")

