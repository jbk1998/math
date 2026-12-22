import numpy as np, tempfile, csv, subprocess
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import min_weight_full_bipartite_matching
from collections import defaultdict
from pathlib import Path
assert __debug__
n=10000
budget={(i,m):lim for i,m,lim,*z in [tuple(map(int,row.split())) for row in Path('cases.txt').read_text().splitlines()]}
cost={};done=set()
for i,_,_,_,v,_,_ in (map(int,row) for row in csv.reader(open('prices.csv'))):
    if i in cost:assert v==cost[i]
    cost[i]=v
with tempfile.TemporaryDirectory() as td:
    exe=td+'/dump'
    source=Path('budget.cpp').read_text().split('#endif')[0]+'\n#endif\nreturn 0;}catch(...){return 1;}}}'
    subprocess.run(['g++','-O3','-ftrapv','-x','c++','-std=c++17','-DDUMP','-','-lcrypto','-o',exe],input=source,text=True,check=True)
    passes=0
    for row in csv.reader(open('witnesses.csv')):
        i,m,x,r,u,orig,cycle,*z=map(int,row)
        assert (i,m) not in done;done.add((i,m))
        if x==0:continue
        d=subprocess.run([exe,'holdout.seed',str(i),str(i+1)],capture_output=True,check=True)
        a,b,c=np.frombuffer(d.stderr,dtype='<i8').reshape(-1,3).T
        M=csr_matrix((c,(a,b)),shape=(n,n))
        idx=np.arange(n)
        base=min_weight_full_bipartite_matching(M)[1]
        assert M[idx,base].sum()==cost[i]
        perm=idx.copy();perm[z[::2]]=z[1::2]
        assert np.array_equal(np.sort(perm),idx)
        assert (idx!=perm).sum()==x and x>=m
        alt=base[perm];v=np.asarray(M[idx,alt]).ravel()
        assert (v>0).all() and int(v.sum())-cost[i]==r<=budget[i,m]
        passes+=1; print('verified',i,m,x,r,flush=True)
    assert done==set(budget)
    print('total additional witnesses checked independently',passes)
