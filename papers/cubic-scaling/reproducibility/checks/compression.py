"""Finite checks on chain compression, link edits and quota ranks.
Requires NumPy and SciPy. Tests deterministic operations only.
"""
import random
from math import comb
import numpy as np
from scipy.optimize import linear_sum_assignment

rng=random.Random(912151)
def optimum(weights, edges, K):
    # Each used row has one successor or pays K to end. Free auxiliary
    # rows fill starts and unused auxiliary columns. Real diagonal = omit.
    n=len(weights)
    w=np.zeros((2*n,2*n),dtype=np.int64)
    w[:n,:n]=-10**7
    np.fill_diagonal(w,0)
    w[:n,n:]=np.array(weights)[:,None]-K
    for i,j,c in edges:
        assert i!=j and c>=0
        w[i,j]=max(w[i,j],weights[i]-c)
    i,j=linear_sum_assignment(w,maximize=True)
    return int(w[i,j].sum())

def exhaustive(w,E,K):
    # Independently identify vertex sets and count component boundaries
    # from degree constraints. Include singleton open paths.
    n=len(w)
    best=sum(max(v-K,0) for v in w)
    def step(i,outgoing,incoming,paid):
        nonlocal best
        if i==len(E):
            best=max(best,sum(w[j] if j in outgoing else w[j]-K if j in incoming
                               else max(0,w[j]-K) for j in range(n))-paid)
            return
        step(i+1,outgoing,incoming,paid)
        a,b,c=E[i]
        if a not in outgoing and b not in incoming:
            step(i+1,outgoing|{a},incoming|{b},paid+c)
    step(0,set(),set(),0)
    return best

for _ in range(400):
    n=rng.randint(2,7); K=rng.randint(1,20)
    w=[rng.randrange(14) for i in range(n)]
    edges=[(*rng.sample(range(n),2),rng.randint(0,K)) for _ in range(rng.randint(0,13))]
    assert exhaustive(w,edges,K)==optimum(w,edges,K)
print('400 small directed graphs, independent enumeration vs assignment OK')

moved=paid=hits=0
for _ in range(2300):
    bins=rng.randint(4,13); size=rng.randint(3,11); K=rng.randint(1,35)
    mid=[rng.randint(1,size-2) for j in range(bins)]
    boundaries=set(rng.sample(range(1,bins),rng.randint(0,2)))
    order=list(range(bins));rng.shuffle(order)
    contacts={}; extra={}; touched=set()
    while len(order)>=2:
        b=order.pop(); a=order.pop(); i=max(a,b); j=min(a,b)
        contacts[i]=j; touched.update([i,j])
        if order and rng.random()<.66:
            k=order.pop(); extra[k]=(i,rng.randint(0,K));touched.add(k)
    def make(short):
        w=[]; edges=[]; offset={};p={}
        for a,x in enumerate(mid):
            offset[a]=len(w);p[a]=len(w)+(1 if short else x)
            w.extend([x,1,size-x-1] if short else [1]*size)
        for i in range(len(w)-1):
            if i+1 not in {offset[b] for b in boundaries}:edges.append((i,i+1,0))
        for i,j in contacts.items():
            edges.remove((p[i],p[i]+1,0));edges.append((p[i],p[j],0))
        for k,(i,cost) in extra.items():edges.append((p[k],p[i]+1,cost))
        return w,edges
    w,E=make(False); w2,E2=make(True)
    v=optimum(w,E,K)
    assert v==optimum(w2,E2,K)
    z=optimum([size,0,0]*bins,E2,K)
    assert abs(z-v)<=2*size*len(touched)
    j=rng.randrange(len(E2)); v2=optimum(w2,E2[:j]+E2[j+1:],K)
    assert 0<=v-v2<=K
    moved+=int(z!=v);paid+=int(v!=v2);hits+=len(extra)
print('2300 chain contractions and K-edit / reward bounds OK')
print('reward redistribution changed optimum',moved,'edge deletion changed optimum',paid,'paired arrivals',hits)
# Exact rank-tail tests
N=768
p=[comb(N,k)*19**k for k in range(N+1)]
assert 200*sum(p[:713])<=20**N and 200*sum(p[745:])<=20**N
assert sum(p)==20**N
print('95th percentile ranks OK, lower and upper tail errors',sum(p[:713])/20**N,sum(p[745:])/20**N)
# Rational Machin bounds using alternating series
from fractions import Fraction as F
def at(x,n):
    return sum(F((-1)**k, (2*k+1)*x**(2*k+1)) for k in range(n))
l=16*at(5,8)-4*at(239,5)
u=16*at(5,9)-4*at(239,4)
assert 3<l<u and F(6,1)/l < F(1382,1000)**2
assert F(1,4)-l/12<0
print('gap tangent comparison, strict curvature and upper constant OK')
