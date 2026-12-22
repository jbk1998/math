"""Check three selected matrices with a separate matrix sampler and SciPy optimization."""
import csv,sys,hashlib,struct,subprocess,tempfile,math
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import min_weight_full_bipartite_matching as solve
from fractions import Fraction as Q
assert __debug__
H=1<<64;S=1<<37;n=10000;D=n*S
assert sys.byteorder=='little'
z=Q(1,256)
err=1+D*((8*(1+Q(256,255))+Q(256,255))/H+z**9/(9*(1-z)))
assert err<2
print('one-sided per-edge error in integer units at most',float(err))
seed=bytes.fromhex(Path('holdout.seed').read_text().strip())
table=np.fromfile('thresholds.bin',dtype='<u8')
assert len(table)==n
assert all(int(t)==(255**g * H)//256**g for g,t in enumerate(table,1))
print('All 10000 geometric skip thresholds independently verified.')
def recheck(i,edges):
    buf=hashlib.shake_256(seed+struct.pack('<I',i)).digest(8<<20)
    words=np.frombuffer(buf,dtype='<u8')
    L=words.astype(np.longdouble)
    skip=np.minimum(np.floor(np.log((L+.5)/np.longdouble(H))/np.log(np.longdouble(255)/256)),n).astype(int)
    cursor=0
    marks=[]
    for row in range(n):
        col=-1
        while True:
            col+=1+skip[cursor];cursor+=1
            if col>=n:break
            marks.append((row,col,cursor));cursor+=1
    a,b,ids=np.asarray(marks).T
    assert np.array_equal(a,edges[:,0]) and np.array_equal(b,edges[:,1])
    z=(words[ids]%(1<<56)).astype(np.longdouble)/np.longdouble(H)
    ell=-np.log1p(-z)*D
    assert (np.abs(ell-edges[:,2])<=1.01).all()
    print('index',i,'row, column and continuous cost check',len(a),'arcs',flush=True)
def checkopt(edges,rows):
    a,b,v=edges.T
    A=csr_matrix((v,(a,b)),shape=(n,n))
    pos=np.arange(n)
    sig=solve(A)[1]
    m= sig[a]==b
    inv=np.empty(n,dtype=int);inv[sig]=pos
    base=np.asarray(A[pos,sig]).ravel()
    assert base.sum()==rows[0][4] and m.sum()==n
    dp_best=[int(1e18)]*2;ties=0
    for seed,p,x,r,best,ub,ub2 in rows:
        if len(rows)>0:assert best==rows[0][4]
        B=csr_matrix((v+p*m,(a,b)),shape=(n,n))
        perm=solve(B)[1]
        assert int(B[pos,perm].sum())==best+r+(n-x)*p
        inc=np.asarray(A[pos,perm]).ravel()-base
        if np.count_nonzero(perm!=sig)!=x:ties+=1
        # Separate implementation of the exchange-cycle subset search.
        rem=set(np.flatnonzero(perm!=sig));parts=[]
        while rem:
            i=next(iter(rem));c=0;k=0
            while i in rem:
                rem.remove(i);k+=1;c+=int(inc[i]);i=inv[perm[i]]
            parts.append((k,c))
        dist={0:0}
        for k,c in parts:
            for l,a0 in list(dist.items()):
                dist[l+k]=min(dist.get(l+k,10**18),a0+c)
        for j,m0 in enumerate((500,1000)):
            dp_best[j]=min([dp_best[j]]+[cost for l,cost in dist.items() if l>=m0])
    if not ties:assert dp_best==list(rows[0][5:])
    print('independent penalty optima',len(rows),'ties with changed counts',ties,'best cycles',dp_best,'reported',rows[0][5:],flush=True)
    return len(rows)
with tempfile.TemporaryDirectory() as td:
    exe=td+'/check'
    subprocess.run(['g++','-std=c++17','-O3','-ftrapv','-DDUMP','budget.cpp','-lcrypto','-o',exe],check=True)
    count=0
    for i in [0,42,127]:
        p=subprocess.run([exe,'holdout.seed',str(i),str(i+1)],capture_output=True,check=True)
        rows=[list(map(int,z)) for z in csv.reader(p.stdout.decode().splitlines())]
        path=Path('prices.csv')
        if not path.exists():path=Path('chunks/%02d.csv'%(i//16))
        assert rows==[list(map(int,z)) for z in csv.reader(path.open()) if int(z[0])==i]
        e=np.frombuffer(p.stderr,dtype='<i8').reshape(-1,3)
        recheck(i,e)
        count+=checkopt(e,rows)
    print('passed',count,'independent price checks')
