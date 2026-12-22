from fractions import Fraction as F
import math
import numpy as np
from confirm import bins
assert __debug__
H=1<<56
S=1<<42
# Uniform worst-case power error at most 16/15 in H units, plus floor per term.
err=F(16,15)+12*(1+F(16,15))+F(H,13*16**13)*F(16,15)
assert err < H//S
assert S//16 > 60*S//1000+4*1000
print('worst series+bin error in 2^-56 units',float(err),'allowed',H//S)
x=[0,1,2,16383,16384,H//16-1,H//16,H-1]+[i*(H//16-1)//1000 for i in range(1001)]
words=np.array(x,dtype=np.uint64)
a=np.empty(len(x),dtype=np.int64)
bins(words.ctypes.data,a.ctypes.data,len(x))
for j,y in zip(x,a.tolist()):
    if j>=H//16:
        assert y==S//16
        continue
    u=F(j,H)
    t=sum(u**k/k for k in range(1,13))
    assert F(y-2,S)<=t and t+err/H<=F(y+2,S)
    q=j;z=0
    for k in range(1,13):
        z+=q//k
        q=q*j//H
    assert y==max(1,z>>14)
print('PASS',len(x),'exact sample checks')
