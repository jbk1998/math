"""Finite assignment budget calculation. Critical bounds use integer/rational arithmetic."""
from math import comb, prod
from fractions import Fraction as Q
import csv,sys,json
from collections import defaultdict
from pathlib import Path
assert __debug__
N=768;n=10000;S=1<<37;D=n*S;K=Q(5328312354,10**10);alpha=Q(1,200)
def cdf(k,p):
    a=p.numerator;b=p.denominator-a
    return Q(sum(comb(N,i)*a**i*b**(N-i) for i in range(k+1)),(a+b)**N)
# H~Binomial(N,.05) counts observations exceeding the population 95th percentile.
w=[comb(N,i)*19**(N-i) for i in range(N+1)]
lrank=max(j for j in range(1,N+1) if sum(w[N-j+1:])*200<=20**N)
urank=min(j for j in range(1,N+1) if sum(w[:N-j+1])*200<=20**N)
print('fixed ranks L, U',lrank,urank)
def first(k,l,p):
    assert not p(k) and p(l)
    while l-k>1:
        m=(l+k)//2
        if p(m):l=m
        else:k=m
    return l
def failure_upper(k):
    if k==N:return Q(1)
    return Q(first(-1,10**6,lambda t:t>=0 and cdf(k,Q(t,10**6))<=alpha),10**6)
def log_lower(p):
    # log(1/p) >= 2 sum of first 80 powers for atanh((1-p)/(1+p))
    t=(1-p)/(1+p)
    return 2*sum(t**j/j for j in range(1,160,2))
def mean_bounds(L,U,b,f,g):
    # Integer verification of e-products for the clipped means. Search 1e-10 units.
    assert 0<g<1 and f>0
    Z=10**10
    A=prod(1+f*min(1,x/b) for x in L)*alpha
    H=prod(1-g*min(1,x/b) if x is not None else 1-g for x in U)*alpha
    z=int(b*Z)+1
    if A<=1: low=Q(0)
    else:
        low=Q(first(0,z,lambda i: (1+f*Q(i,Z)/b)**N>A)-1,Z)
        assert 200*(1+f*low/b)**N<=200*A
    if (1-g)**N>=H: high=b
    else:
        high=Q(first(0,z,lambda i: i==z or (1-g*Q(i,Z)/b)**N<=H),Z)
        high=min(high,b)
        assert (1-g*high/b)**N<=H
    return low,high
def up(x):
    if x is None:return 'inf'
    return -((-x*10**10)//1)/10000 # report in micro cost units
def down(x):return (x*10**10//1)/10000
raw=defaultdict(list)
for row in csv.reader(open('prices.csv')):
    i,*a=map(int,row);raw[i].append(tuple(a))
assert set(raw)==set(range(N))
out={};intervals=[]
for m,f,g in [(500,Q(1),Q(1,2)),(1000,Q(9,5),Q(3,5))]:
    d=Q(m,n);z=100*d;B=K*d**3*(1+3/z+20/z**2)
    L=[]; U=[]; inc=[]; sols=[]; cases=[]; ndp=0; below=0; above=0
    for i in range(N):
        rows=raw[i]
        if rows==[(-1,0,0,0,0,0)]:
            L.append(Q(0));U.append(None);intervals.append([m,i,0,'inf','unknown','','']);continue
        assert rows[0][:3]==(0,0,0) and rows[1][:3]==(2,0,0)
        assert len({t[0] for t in rows})==len(rows)
        assert len({t[3:] for t in rows})==1
        assert all(p>=0 and 0<=x<=n and 0<=r<=p*x for p,x,r,*_ in rows)
        assert all(r-p*x<=r0-p*x0 for p,x,r,*_ in rows for p0,x0,r0,*_ in rows)
        lo=max(r+p*(m-x) for p,x,r,*_ in rows)
        direct=min(r for p,x,r,*_ in rows if x>=m)
        hi=rows[0][4 if m==500 else 5]
        ndp+=hi<direct
        assert 0<=lo<=hi<=direct
        l=max(Q(lo-2*n,D),Q(0));u=Q(hi+2*n,D)
        L.append(l);U.append(u)
        s=round(3*K*d**2*S)
        x,r=next((x,r) for p,x,r,*_ in rows if p==s)
        inc.append(x);sols.append(len(rows))
        cases.append(i)
        below+=u<Q(9,10)*K*d**3; above+=l>Q(11,10)*K*d**3
        intervals.append([m,i,down(l),up(u),'pass' if u<=B else ('fail' if l>B else 'unresolved'),x,int(hi<direct)])
    k=sum(x is None or x>B for x in U)
    ph=failure_upper(k); assert ph<1 and cdf(k,ph)<=alpha
    a,h=mean_bounds(L,U,B,f,g)
    tail=B*ph/log_lower(ph)
    ls=sorted(L);us=sorted(U,key=lambda u:float('inf') if u is None else u)
    res=dict(forecast_micro=float(K*d**3*10**6),budget_micro=float(B*10**6),trials=N,uncertifiable_matrices=N-len(inc),passes=N-k,inconclusive=k-sum(l>B for l in L),definite_excess=sum(l>B for l in L),
             exact_binomial_p_at_5pct=float(cdf(k,Q(1,20))),failure_upper=float(ph),coverage_lower=float(1-ph),
             mean95_micro=[down(a),up(h+tail)],clipped_mean_micro=[down(a),up(h)],upper_tail_micro=up(tail),
             q95_micro=[down(ls[lrank-1]),up(us[urank-1])],order_ranks=[lrank,urank],
             sample_mean_micro=[down(sum(L)/N),up(sum(U)/N) if all(u is not None for u in U) else 'inf'],
             median_bounds_micro=[down(ls[N//2-1]),up(us[N//2])],
             avg_price_changes=sum(inc)/len(inc),avg_prices=sum(sols)/len(sols),cycle_improvements=ndp,
             misses_low=below,misses_high=above)
    print(m,json.dumps(res,indent=2));out[str(m)]=res
with open('brackets.csv','w') as fp:
    wr=csv.writer(fp);wr.writerow('quota index lower_micro upper_micro budget_status penalty_count cycle_improved'.split());wr.writerows(intervals)
Path('bounds.json').write_text(json.dumps(out,indent=2)+'\n')
