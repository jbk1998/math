"""Exact stress tests for forest determinant, hazard, bin compression, cut credit.
Use Python 3.11+ with assertions enabled. No study data required."""
from fractions import Fraction as F
from itertools import combinations, product, permutations
from random import Random
from math import prod
assert __debug__
rnd=Random(88407)
def invert(a):
    n=len(a)
    b=[list(x)+[F(i==j) for j in range(n)] for i,x in enumerate(a)]
    d=F(1)
    for j in range(n):
        k=next(i for i in range(j,n) if b[i][j])
        if k!=j:
            b[j],b[k]=b[k],b[j]
            d=-d
        t=b[j][j]; d*=t
        b[j]=[x/t for x in b[j]]
        for i in range(n):
            if i!=j:
                v=b[i][j]
                b[i]=[x-v*y for x,y in zip(b[i],b[j])]
    return d,[x[n:] for x in b]
def sub(a,s):return [[a[i][j] for j in s] for i in s]
checks=0
for n in range(2,9):
    I=list(range(n))
    w=[F((n-i)*(n-i+1),n*(n+1)) for i in I]+[F(0)]
    p=[sum((w[j]-w[j+1])/((j+1)*w[i]) for j in I[i:]) for i in I]
    Q=[[p[max(i,j)]*w[max(i,j)]/w[i] for j in I] for i in I]
    pi=[v/sum(w) for v in w[:-1]]
    assert all(sum(row)==1 for row in Q)
    assert all(pi[i]*Q[i][j]==pi[j]*Q[j][i] for i in I for j in I)
    a=[[F(i==j)-Q[i][j] for j in I] for i in I]
    det,Ai=invert([[x+p[i] for x in a[i]] for i in I])
    assert det==1
    for k in range(1,n+1):
        for s in combinations(I,k):
            o=[i for i in I if i not in s]
            detB,invB=invert(sub(Ai,s))
            rankfactor=sum(pi[j]*sum(invB[i]) for i,j in enumerate(s))/(n*sum(x*y for x,y in zip(p,pi)))
            minor=invert(sub(a,o))[0]
            assert minor==detB*rankfactor
            if n<=5:
                mass=0
                for tree in product(I,repeat=len(o)):
                    f=dict(zip(o,tree))
                    def reaches(j):
                        for _ in range(n):
                            if j in s:return True
                            j=f[j]
                        return False
                    if all(map(reaches,o)):mass+=prod(Q[i][j] for i,j in f.items())
                assert mass==minor
            checks+=1
print('PASS determinant + rank-one complements n=2..8',checks,'subsets; rooted forest direct sum n<=5')
# Effective value of arbitrary cycle/path packing on a small directed graph
# from vertex-weighted partial matchings. Compare direct enumeration vs matching DP.
def direct(w,E,K):
    n=len(w); total=0
    def rec(i,head,tail,gain):
        nonlocal total
        if i==n:
            total=max(total,gain+sum(w[j] for j in head|tail)-K*len(tail-head))
            return
        rec(i+1,head,tail,gain)
        for j in range(n):
            if (i,j) in E and j not in head:rec(i+1,head|{j},tail|{i},gain-E[i,j])
    rec(0,set(),set(),0)
    return total
def solve(w,E,K):
    n=len(w)
    tab={0:0}
    for i in range(n):
        options=[(i,K-w[i])]+[(j,K-cost) for (u,j),cost in E.items() if u==i]
        a=tab.copy()
        for m,v in tab.items():
            for j,d in options:
                if not m>>j&1:
                    z=m|(1<<j)
                    a[z]=max(a.get(z,0),v+d)
        tab=a
    return max(tab.values())-sum(K-x for x in w)
count=0
for n in range(2,8):
    for _ in range(250):
        K=19
        w=[rnd.randrange(5) for i in range(n)]
        E={(i,j):rnd.randrange(20) for i in range(n) for j in range(n) if i!=j and rnd.random()<.29}
        v=solve(w,E,K)
        assert v==direct(w,E,K)
        if E:
            x=rnd.choice(list(E))
            t=E.copy();del t[x]
            assert 0<=v-solve(w,t,K)<=K
        for (i,j),d in E.items():
            if d or sum(u==i for u,v0 in E)!=1 or sum(v0==j for u,v0 in E)!=1:continue
            def con(t):return (i if t==j else t)-int((i if t==j else t)>j)
            t={(con(a),con(b)):c for (a,b),c in E.items() if (a,b)!=(i,j)}
            w1=w.copy();w1[i]+=w[j];w1.pop(j)
            assert solve(w1,t,K)==v
            count+=1
print('PASS 1500 packed optima and single edge edit checks,',count,'applicable unbranched contractions')
# Two equal-length bins and a cut. Move contact locations including jump arrival.
# For overlapping cuts/special sources we intentionally do NOT assume free relocation.
tests=0
for j,i in product(range(1,4),repeat=2):
    for target in (None,0,1,2):
        for c in (0,3,10):
            E={(x,x+1):0 for x in range(9)}
            del E[5+i,6+i];E[5+i,j]=0
            # optional extra source outside the bins and link to restart
            if target is not None:
                E[10,6+i]=c;E[9,10]=target
            w=[1]*10+[2]
            v=solve(w,E,11)
            g=[5,0,0,5,0,0,2]
            F0={(0,1):0,(1,2):0,(2,3):0,(3,4):0,(4,1):0}
            if target is not None:F0[6,5]=c;F0[5,6]=target
            assert abs(solve(g,F0,11)-v)<=10
            tests+=1
print('PASS binned cut/reset examples',tests)
# Exact rational factorial expansion
q=F(4,3);r=F(2,3);uv=4/q/12
assert -r*r*5*uv/2+r*r*uv/4==-F(1,4)
print('PASS gap quadratic coefficient',-r*r*5*uv/2+r*r*uv/4)


# Deferred sampling: raw destinations plus padded attempt vs first drawing
# the whole attempt stream. Reveal enough attempts to see skipped proposals
# and availability bias. Check the exact conditional joint measure, not only
# the marginal mean eligibility. Two distinct starts can share a source.
from collections import Counter
labels=range(5)
slots=list(permutations(range(3),2))
def observe(stream,pair,sources):
    # One initial wave of labels {0,1}; follow until a repeat or an old label;
    # the length and rejected/unused slots both depend on the stream.
    f=(0,1,3,1,4)
    seen={0,1}
    record=[]
    for k,v in enumerate(stream):
        if len(seen)==5:break
        if v in seen:
            record.append((k,()))
            continue
        branch=[]
        while v not in seen:
            seen.add(v)
            branch.append(v)
            v=f[v]
        record.append((k,tuple(branch)))
    dest=tuple(stream[j] for j in pair)
    allowed=tuple(v<(2,4)[s] for s,v in zip(sources,dest))
    return tuple(record),pair,dest,sources,allowed
real,reverse=Counter(),Counter()
for x,y,pad in product(labels,repeat=3):
    for sources in product(range(2),repeat=2):
        for pair in slots:
            stream=[pad]*3
            stream[pair[0]]=x
            stream[pair[1]]=y
            real[observe(stream,pair,sources)]+=1
for stream in product(labels,repeat=3):
    for pair in slots:
        for sources in product(range(2),repeat=2):
            reverse[observe(stream,pair,sources)]+=1
assert real==reverse and sum(real.values())==3000
# A proposal needs its OWN successful slot. Count the possible extra
# links under a destination-only rule, including duplicates and unused
# attempts. No reallocation on the shorter list of successes is allowed.
different=0
for record,pair,dest,sources,allowed in real:
    accepted={slot:branch[0] for slot,branch in record if branch}
    own={slot for slot,ok in zip(pair,allowed) if ok and slot in accepted}
    liberal={slot for slot,v,ok in zip(pair,dest,allowed) if ok and v in accepted.values()}
    assert own<=liberal and len(liberal-own)<=3-len(accepted)
    different+=own!=liberal
assert different>0
# First draw 2 leads to 3; second draw 2 is rejected. An allocated
# proposal on that second draw is missing, not redirected to the first.
record,pair,dest,_,allowed=observe((2,2,4),(1,2),(1,1))
assert record==((0,(2,3)),(1,()),(2,(4,))) and dest[0]==2 and allowed[0]
assert pair[0] not in {j for j,branch in record if branch}
print('PASS exact raw versus deferred attempt table',sum(real.values()),'records,',len(real),'atoms')
# Adversarial prefix insertions and unequal subset sizes: the chosen sets
# need not agree by rank; pair by identity on common real slots.
cases=0
for size in range(1,8):
    for cap in range(1,size+2):
        for pos in range(size+1):
            seq=list(range(size))
            padded=[-i-1 for i in range(cap)]
            left=(seq+padded)[:cap]
            right=(seq[:pos]+[size]+seq[pos:]+padded)[:cap]
            common=set(left)&set(right)
            assert len(common)>=cap-1
            images=dict(zip(sorted(set(left)-common),sorted(set(right)-common)))
            for k in common:images[k]=k
            assert set(images.values())==set(right)
            for u in range(cap+1):
                for v in range(cap+1):
                    order=rnd.sample(left,cap)
                    A=set(order[:u])
                    B=set(images[t] for t in order[:v])
                    assert len(A^B)<=abs(u-v)+2
                    cases+=1
print('PASS one-edit padded prefix coupling',cases,'choices of sizes and insertion point')
# Shifted-price comparison: integer perturbations in [-1,1] give rho=2n.
# Integer units for n times objectives; no approximate LP decisions.
trials=swapped=0
for n in range(2,6):
    perms=list(permutations(range(n)))
    def dist(a,b):return sum(u!=v for u,v in zip(a,b))
    def totals(a):return [sum(row[j] for row,j in zip(a,p)) for p in perms]
    for _ in range(160):
        E=[[rnd.randrange(2,17) for j in range(n)] for i in range(n)]
        Y=[[v+rnd.randrange(-1,2) for v in row] for row in E]
        a,b=totals(E),totals(Y)
        x,y=perms[a.index(min(a))],perms[b.index(min(b))]
        x0=dist(x,y)
        swapped+=x!=y
        assert 0<=b[perms.index(x)]-min(b)<=2*x0
        def value(tot,old,price):
            return max(price*dist(old,p)-n*z for p,z in zip(perms,tot))+n*min(tot)
        rho=2*n
        for s in (rho+1,2*rho,5*rho):
            assert value(a,x,s-rho)-(s+rho)*x0<=value(b,y,s)<=value(a,x,s+rho)+s*x0
            trials+=1
print('PASS shifted price inequalities',trials,'tests;',swapped,'changed incumbent pairs among 640 trials')


# Shared within a raw-slot pair, independent across waves. Relabel the
# ideal slots via the fixed bijection. The first b pairs have no common
# successful name. This range includes the all-placeholder case.
from collections import Counter
from math import comb, factorial
def shared_slot_check():
    checks = 0
    for m in range(1,7):
        slots = tuple(range(m))
        orderings = list(permutations(slots))
        image = tuple(reversed(slots))
        for size in range(m+1):
            for relabel in (slots, image):
                counts = Counter(tuple(sorted(relabel[i] for i in order[:size]))
                                 for order in orderings)
                assert len(counts) == comb(m, size)
                assert set(counts.values()) == {factorial(m)//comb(m, size)}
        for order in orderings:
            for u, v in product(range(m+1), repeat=2):
                common = order[:min(u, v)]
                for b in range(m+1):
                    paired = sum(slot >= b for slot in common)
                    assert u+v-2*paired <= abs(u-v)+2*b
                    checks += 1
    # Independent orderings on the two sides fail even with no bad names.
    orders = list(permutations(range(4)))
    separate = sum(len(set(l[:2]) ^ set(r[:2])) for l,r in product(orders, repeat=2))
    assert separate == 2*len(orders)**2
    # Independent priorities across the two transfers give a product law.
    marg = Counter(tuple(sorted(z[:2])) for z in orders)
    joint = Counter((tuple(sorted(l[:2])), tuple(sorted(r[:2])))
                    for l, r in product(orders, repeat=2))
    assert all(joint[a,b] == marg[a]*marg[b] for a,b in product(marg,repeat=2))
    return checks
print('PASS paired raw-slot loss bound',shared_slot_check(),'order/size/placeholder cases')
