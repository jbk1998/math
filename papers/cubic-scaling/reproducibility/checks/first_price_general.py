"""Small, independent stress test of the undirected first change. Python stdlib."""
from math import exp, sqrt
from functools import lru_cache
from random import Random
from itertools import combinations
rng=Random(164182)
if not __debug__:raise RuntimeError('Enable assertions')

def matching(lengths,n):
    @lru_cache(None)
    def best(mask):
        if not mask:return 0,()
        bit=mask&-mask;u=bit.bit_length()-1
        rest=mask-bit
        y=rest
        ans=(float('inf'),())
        while y:
            b=y&-y
            v=b.bit_length()-1
            cost,edges=best(rest-b)
            ans=min(ans,(cost+lengths[u,v],((u,v),)+edges))
            y-=b
        return ans
    return best((1<<n)-1)

def allmatch(t):
    if not t:
        yield ()
    for i in range(1,len(t)):
        for p in allmatch(t[1:i]+t[i+1:]):yield ((t[0],t[i]),)+p

# Check against every matching and every competitive slope on three sizes.
tests=0
for n in (4,6,8):
    family=list(allmatch(tuple(range(n))))
    for trial in range(100):
        x={e:rng.randrange(1,1<<36) for e in combinations(range(n),2)}
        z,M=matching(x,n)
        assert (z,M)==min((sum(x[e] for e in p),p) for p in family)
        for s in (1000000,10**9,10**10,10**11):
            # Avoid equality with a competing line by strict integer cross-products.
            lose=min(sum(x[e] for e in p)-z-s*len(set(M)-set(p)) for p in family if p!=M)
            assert lose!=0
            w={e:v+s*(e in M) for e,v in x.items()}
            _,L=matching(w,n)
            assert (M==L)==(lose>0)
            if L==M:
                assert min(w[e] for e in L)>s
                assert {e:v-s*(e in L) for e,v in w.items()}==x
            tests+=1
print('PASS independent enumeration and translation',tests,'tests on orders 4,6,8')
# A diagnostic at y=1. For each underlying Exp array compare the Bernoulli
# survival and the exponentially weighted empty interval in the ORIGINAL graph.
# Report paired standard errors, not a theorem acceptance rule.
for n,reps in [(6,8000),(10,4000),(14,1200)]:
    m=n//2;s=1/m;z=exp(s/2)
    diff=[];wins=void=count=other=0
    for _ in range(reps):
        x={e:n*rng.expovariate(1) for e in combinations(range(n),2)}
        _,p=matching(x,n)
        _,q=matching({e:v+s*(e in p) for e,v in x.items()},n)
        j=sum(x[e]<=s for e in p)
        wins+=p==q;void+=not j;count+=j
        other+=sum(v<=s for v in x.values())-j
        diff.append(int(p==q)-z*int(not j))
    mean=sum(diff)/reps
    se=sqrt(sum((v-mean)**2 for v in diff)/(reps*(reps-1)))
    print(f'N={n} reps={reps} survival={wins/reps:.6f} weighted_void={z*void/reps:.6f} paired_delta={mean:.6f} se={se:.6f} selected={count/reps:.6f} unselected={other/reps:.6f}')
print('asymptotic survival target',exp(-0.5),'limiting selected and unselected means 0.5; no convergence test')

