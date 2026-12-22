"""Recompute the final statistics using the verification pass and SciPy quantiles."""
import numpy as np, csv, json
from scipy.stats import beta,binom
assert __debug__
t=np.loadtxt('verified.csv',delimiter=',',dtype=np.int64)
results=json.load(open('population.json'))
dedup={(int(r[0]),int(r[1])):int(r[4]) for r in csv.reader(open('final.csv'))}
assert len(t)==len(dedup)==1536
assert {(int(i),int(m)):int(cost) for i,m,cost,*_ in t}==dedup
for m,f,g in [(500,1,.5),(1000,1.8,.6)]:
 a=results[str(m)]
 d=m/10000
 k=.5328312354;B=k*d**3*(1+3/(d*100)+20/(d*100)**2)
 r=t[t[:,1]==m]
 assert np.all(r[:,3]>=m)
 cost=r[:,2]/(10000*2**37)
 lo,hi=[np.sort(cost+x*2/2**37) for x in [-1,1]]
 assert len(cost)==768
 n=len(cost)
 fails=(hi>B).sum()
 upper=beta.ppf(.995,fails+1,n-fails)
 assert 0<=a['failure_upper']-upper<=1.00000001e-6
 assert abs(binom.cdf(fails,n,.05)-a['exact_binomial_p_at_5pct'])<1e-14
 assert fails==n-a['passes']==(lo>B).sum()
 j,h=a['order_ranks'];assert binom.cdf(j-1,n,.95)<=.005<binom.cdf(j,n,.95)
 assert binom.sf(h-1,n,.95)<=.005<binom.sf(h-2,n,.95)
 lower=B/f*np.expm1(np.log1p(f*np.minimum(1,lo/B)).mean()+np.log(.005)/n)
 high=-B/g*np.expm1(np.log1p(-g*np.minimum(1,hi/B)).mean()+np.log(.005)/n)
 tail=B*a['failure_upper']/(-np.log(a['failure_upper']))
 for title,values in [('mean95_micro',[lower,high+tail]),('q95_micro',[lo[j-1],hi[h-1]]),('sample_mean_micro',[lo.mean(),hi.mean()])]:
    gaps=(1e6*np.array(values)-np.asarray(a[title]))*np.array([1,-1])
    assert np.all(gaps>=-1e-9) and np.all(gaps<.00021), (title,gaps)
 forecast=k*d**3
 print('quota',m,'CP upper',upper,'mean',cost.mean(),'std',cost.std(ddof=1),'sample percentiles [5,50,95], inverted CDF',np.quantile(cost,[.05,.5,.95],method='inverted_cdf')*1e6)
 print('observed inside 10pct',sum((lo>=.9*forecast)&(hi<=1.1*forecast)),'Q endpoints',lo[j-1],hi[h-1],'fixed band 95 upper order r',h,'target reached exactly',sum(r[:,3]==m))
 print('all checks passed for this quota')
print('Max reverse cycles',t[:,4].max(),'max pack',t[:,5].max())
