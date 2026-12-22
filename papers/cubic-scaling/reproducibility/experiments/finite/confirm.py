"""Reproducible finite-size assignment checks. Python 3, numpy, scipy. Run without -O."""
import itertools,sys,csv,time,hashlib,ctypes
from pathlib import Path
assert __debug__
bins=ctypes.CDLL(str(Path(__file__).resolve().with_name("bins.so"))).bins
bins.argtypes=[ctypes.c_void_p,ctypes.c_void_p,ctypes.c_int]
bins.restype=None
from multiprocessing import Pool
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import min_weight_full_bipartite_matching
from scipy.optimize import linear_sum_assignment
S=2**42
def check(n,r,c,v,start,cut,perm,root=None):
    # Construct integer shortest-path dual potentials. Verify objective and
    # all n^2 reduced costs (skipped arcs via one bound on their cost).
    assert np.array_equal(np.sort(perm),np.arange(n))
    inv=np.argsort(perm)
    j=inv[c]
    match=(j==r)
    assert match.sum()==n
    base=v[match]
    assert 0<=v.min() and v.max()*int(n+5)<2**60
    diff=v-base[r]
    p=np.zeros(n,dtype=np.int64)
    if root is not None:
        p[:]=2**60
        p[root]=0
    for k in range(n+1):
        b=np.minimum.reduceat(diff+p[j],start)
        if np.array_equal(p,b):break
        p=b
    else:raise AssertionError("negative cycle")
    assert np.max(p)<2**60 and np.min(p)>-2**60
    slack=diff+p[j]-p[r]
    assert slack.min()>=0 and (slack[match]==0).all()
    # If an arc was dropped it costs >= cut even after adding a penalty.
    if len(r)<n*n:assert cut-base.max()+p.min()-p.max()>0
    if root is None:return
    tree=(~match)&(slack==0)
    assert tree.sum()==n-1 and np.array_equal(r[tree],np.delete(np.arange(n),root))
    parent=np.full(n,-1,dtype=int);parent[r[tree]]=j[tree]
    h=np.zeros(n,dtype=int)
    deg=np.bincount(j[tree],minlength=n)
    queue=list(np.flatnonzero(deg==0))
    for x in queue:
        y=parent[x]
        if y<0: continue
        h[y]=max(h[y],h[x]+1);deg[y]-=1
        if deg[y]==0:queue.append(y)
    assert len(queue)==n
    assert cut-base.max()+p.min()-p.max()>4*n
    edges=(j!=r)&(slack<=4*n)
    deg=np.bincount(j[edges],minlength=n)
    adj=[[] for _ in range(n)]
    for a,b in zip(r[edges],j[edges]):adj[a].append(b)
    queue=list(np.flatnonzero(deg==0))
    for a in queue:
        for b in adj[a]:
            deg[b]-=1
            if deg[b]==0:queue.append(b)
    return parent,h,len(queue)==n
def run(arg):
    try: return evaluate(arg)
    except Exception as e:
        print("FAILED",arg,repr(e),flush=True)
        return [dict(n=arg[0],seed=arg[1],t0=100,prices=0,stable=False,lower=False,upper=False,both=False,lower_ratio=0,upper_ratio="inf")]
def evaluate(arg):
    n,seed,phase=arg
    assert phase==6 and n==1000
    key=bytes.fromhex(Path("seed6.txt").read_text().strip())
    assert len(key)==32
    words=np.frombuffer(hashlib.shake_256(key+seed.to_bytes(4,'little')).digest(8*n*n),dtype='<u8').astype(np.uint64,copy=False)
    root=0
    cut=60*S//n
    a=np.empty((n,n),np.int64)
    bins(words.ctypes.data,a.ctypes.data,n*n)
    r,c=np.where(a<cut)
    v=a[r,c]
    a=csr_matrix((v,(r,c)),shape=(n,n))
    assert np.array_equal(a.indices,c) and len(a.data)==len(v)
    start=a.indptr[:-1]
    opt=min_weight_full_bipartite_matching(a)[1]
    parent,ht,stable=check(n,r,c,v,start,cut,opt,root)
    m0=(c==opt[r]);cost0=int(v[m0].sum())
    pos=np.argsort(opt)
    if seed<3:
        dense=np.full((n,n),cut,dtype=float);dense[r,c]=v
        assert np.array_equal(opt,linear_sum_assignment(dense)[1])
    if n<=8:
        perms=np.array(list(itertools.permutations(range(n))))
        costs=dense[np.arange(n),perms].astype(np.int64).sum(1)-cost0
        changes=(perms!=opt).sum(1)
        assert costs.min()==0
    cache={0:(0,0,0)}
    def solve(pen):
        if pen not in cache:
            w=v+pen*m0
            a.data=w
            z=min_weight_full_bipartite_matching(a)[1]
            check(n,r,c,w,start,cut,z)
            moved=(z!=opt)
            k=int(moved.sum())
            jumps=int(np.count_nonzero(moved & (pos[z]!=parent)))
            excess=int(v[c==z[r]].sum())-cost0
            assert excess>0 or k==0
            if n<=8:assert (costs-pen*changes).min()==excess-pen*k
            cache[pen]=(k,excess,jumps)
        return cache[pen]

    import math
    t0=math.isqrt(10*n-1)+1
    price=max(1,round(t0*t0*S/(4*n**3)))
    while True:
        solve(price)
        if price*n>=S:break
        price=(3*price+1)//2
    low=high=stable
    worst_lo=1.e20
    worst_hi=0.
    for t in range(t0,n//4+1):
        # True excess deviates from rounded excess by at most 4n units.
        lb=max(z+p*(t-k) for p,(k,z,_) in cache.items())-4*n
        ub=min((z for k,z,_ in cache.values() if k>=t), default=n*S)+4*n
        # F is constant on ((t-1)/n,t/n]. Include t=t0 separately.
        left=max(t0,t-1)
        low=low and 25*lb*n**3>=2*S*t**3
        high=high and ub*n**3<=10*S*left**3
        worst_lo=min(worst_lo,lb*n**3/(S*t**3))
        worst_hi=max(worst_hi,ub*n**3/(S*left**3))
    return [dict(n=n,seed=seed,t0=t0,prices=len(cache)-1,stable=stable,lower=low,upper=high,both=low and high,
                 lower_ratio=worst_lo,upper_ratio=worst_hi)]
if __name__=='__main__':
    n,N,phase,workers=map(int,sys.argv[1:]);t=time.time()
    assert N==256 and phase==6 and n==1000
    with Pool(workers) as pool, open(f'confirm_{n}_{phase}.csv','w',newline='') as out:
        for i,rows in enumerate(pool.imap(run,[(n,s,phase) for s in range(N)])):
            if not i:
                wr=csv.DictWriter(out,fieldnames=rows[0].keys());wr.writeheader()
            wr.writerows(rows);out.flush()
            if i%10==0:print(n,i+1,time.time()-t,flush=True)
    print(n,N,phase,time.time()-t)
