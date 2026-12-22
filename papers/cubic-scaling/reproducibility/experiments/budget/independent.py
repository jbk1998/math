"""A second numerical/statistical calculation from raw price rows, without importing analyze.py."""
import csv, json
import numpy as np
from scipy.stats import binom, beta
from fractions import Fraction
import itertools,math
assert __debug__
r=json.load(open('bounds.json'))
obs=np.loadtxt('prices.csv',delimiter=',',dtype=np.int64)
N=768; n=10000;D=n*2**37
assert set(obs[:,0])==set(range(N))
assert np.all(obs[:,1]>=0) # this verifier is for the observed batch with no sampler failures
assert len(obs)==sum(1 for z in open('prices.csv'))
print(len(obs),'price objectives with no drops')
for m,g,h in [(500,1,.5),(1000,1.8,.6)]:
    d=m/n
    B=.5328312354*d**3*(1+3/(100*d)+20/(100*d)**2)
    L=[];U=[]
    for i in range(N):
        rows=obs[obs[:,0]==i]
        L.append(max(0,max(rows[:,3]+(m-rows[:,2])*rows[:,1])-2*n)/D)
        U.append((rows[0,5+int(m==1000)]+2*n)/D)
    L,U=map(np.sort,(L,U))
    a=r[str(m)]
    fail=(U>B).sum()
    CP=beta.ppf(.995,fail+1,N-fail)
    assert 0<=a['failure_upper']-CP<=1.000001e-6
    assert abs(binom.cdf(fail,N,.05)-a['exact_binomial_p_at_5pct'])<1e-12
    j,k=a['order_ranks']
    assert binom.cdf(j-1,N,.95)<=.005<binom.cdf(j,N,.95)
    assert binom.sf(k-1,N,.95)<=.005<binom.sf(k-2,N,.95)
    q=[L[j-1],U[k-1]]
    lower=B/g*np.expm1(np.log1p(g*np.minimum(1,L/B)).mean()+np.log(.005)/N)
    upper=B/(-h)*np.expm1(np.log1p(-h*np.minimum(1,U/B)).mean()+np.log(.005)/N)
    end=B*a['failure_upper']/(-np.log(a['failure_upper']))
    for title,values in [('mean95_micro',[lower,upper+end]),('q95_micro',q),('sample_mean_micro',[L.mean(),U.mean()])]:
        gaps=(1e6*np.array(values)-np.asarray(a[title]))*np.array([1,-1])
        assert np.all(gaps>=-1e-9) and np.all(gaps<.00021), (title,gaps)
    print('quota',m,'confirmed. CP upper',CP,'quantile',q,'population mean',lower,upper+end)
# Complete enumeration of all assignments for small sizes, all quotas.
rng=np.random.default_rng(4524)
ct=0
for n in range(2,9):
    idx=np.arange(n)
    perms=np.array(list(itertools.permutations(idx)))
    for rep in range(16):
        Y=rng.exponential(size=(n,n))
        vals=Y[idx,perms].sum(axis=1);i=vals.argmin();sig=perms[i]
        excess=vals-vals[i]
        x=(sig!=perms).sum(axis=1)
        for s in [0,.001,.1,.5,1,2,8]:
            h=(excess-s*x/n).argmin()
            alt=perms[h];inv=np.argsort(sig)
            dif=Y[idx,alt]-Y[idx,sig]
            rem=set(idx[sig!=alt]);cyc=[]
            while rem:
                a=next(iter(rem));z=[]
                while a in rem:
                    z.append(a);rem.remove(a);a=inv[alt[a]]
                cyc.append((len(z),dif[z].sum()))
            for m in range(1,n+1):
                exact=min(excess[x>=m])
                lo=excess[h]+s*(m-x[h])/n
                assert lo<=exact+1e-12
                for bits in itertools.product((0,1),repeat=len(cyc)):
                    if sum(bit*z[0] for bit,z in zip(bits,cyc))>=m:
                        assert sum(bit*z[1] for bit,z in zip(bits,cyc))>=exact-1e-12
                ct+=1
print('all',ct,'small matrix/price/quota comparisons passed')
