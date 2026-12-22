"""Post-hoc witness from the frozen price grid. Does not change the observed outcomes."""
import numpy as np,hashlib
from pathlib import Path
from scipy.optimize import linear_sum_assignment
from confirm import bins,check,S
from scipy.sparse import csr_matrix
assert __debug__
n=1000
seed=bytes.fromhex(Path("seed6.txt").read_text().strip())
u=np.frombuffer(hashlib.shake_256(seed+(236).to_bytes(4,'little')).digest(8*n*n),'<u8').astype(np.uint64,copy=False)
a=np.empty((n,n),np.int64)
bins(u.ctypes.data,a.ctypes.data,n*n)
cut=60*S//n
r,c=np.where(a<cut)
v=a[r,c]
start=csr_matrix((v,(r,c)),shape=(n,n)).indptr[:-1]
i=np.arange(n)
opt=linear_sum_assignment(a)[1]
parent,_,ok=check(n,r,c,v,start,cut,opt,0)
assert ok
p=round(100**2*S/(4*n**3))
b=a.copy();b[i,opt]+=p
z=linear_sum_assignment(b)[1]
check(n,r,c,v+p*(c==opt[r]),start,cut,z)
f=np.argsort(opt)[z]
seen=set()
cycles=[]
for j in np.flatnonzero(z!=opt):
    if j in seen:continue
    x=j;cy=[]
    while x not in seen:
        cy.append(int(x));seen.add(x);x=f[x]
    assert x==j and sum(parent[x]!=f[x] for x in cy)==1
    cycles.append(cy)
    print('zero-based cycle',len(cy),cy)
E=int((a[i,z]-a[i,opt]).sum())
assert p==10995116 and sorted(map(len,cycles))==[24,78] and E==166311702
assert (E+4000)*10**8 < 3782*S and 3782<8000
print("price",p,"excess",E,"certified upper",(E+4000)/S,"threshold",8e-5)
