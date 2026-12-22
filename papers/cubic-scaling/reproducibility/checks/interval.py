"""Independent transformed fourth order system with direct H*H integral.
No library or author code. Python 3.11+. Fixed-point integer intervals.
"""
from fractions import Fraction as F
from decimal import Decimal, getcontext
from math import isqrt
getcontext().prec=50
assert __debug__
U=10**85
N,m,L=112,72,12
rem=-((-L*U*(L+1)**(m+1))//((N-L-1)*N**m))
def div(x,d):
    a,b=x
    return a//d,-((-b)//d)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def sub(x,y):return x[0]-y[1],x[1]-y[0]
def conv(x,y,j):
    lo=hi=0
    for i in range(j+1):
        a,b=x[i]; c,d=y[j-i]
        v=a*c,a*d,b*c,b*d
        lo+=min(v)
        hi+=max(v)
    return div((lo,hi),U)
def real(v):return Decimal(v)/Decimal(U)
def shoot(value):
    a=F(value)*U
    assert a.denominator==1
    t=int(2*a)
    state=[(t,t),(0,0),(t,t),(0,0),(0,0)]
    posmin=U
    for step in range(7*N):
        assert all(-L*U<=l<=h<=L*U for l,h in state)
        S,D,P,Q,I=series=[[v] for v in state]
        for j in range(m):
            der=(Q[j],P[j],sub(conv(S,Q,j),D[j]),sub(conv(S,P,j),S[j]),
                 div(sub(conv(P,P,j),conv(Q,Q,j)),4))
            for c,z in zip(series,der):
                c.append(div(z,N*(j+1)))
        for f,g in [(S,D),(P,Q)]:
            for op in [add,sub]:
                lo=op(f[0],g[0])[0]+sum(min(0,op(f[j],g[j])[0]) for j in range(1,m+1))-2*rem
                assert lo>0,(step,real(lo))
                posmin=min(posmin,lo//2)
        state=[(sum(z[0] for z in c)-rem,sum(z[1] for z in c)+rem) for c in series]
    S,D,P,Q,I=state
    X,Y,h,k=(div(op(f,g),2) for f,g in [(S,D),(P,Q)] for op in [sub,add])
    print('a',value,'positive lower',real(posmin))
    for label,z in zip('XYhkI',(X,Y,h,k,I)):
        print(label,'endpoints (display rounded)',real(z[0]),real(z[1]),'width',real(z[1]-z[0]))
    return k,X,I
print('scale',U,'N',N,'degree',m,'remainder',real(rem))
lo='0.7323228047900'
hi='0.7323228047902'
k,_,I=shoot(lo)
assert k[1]<U*F(lo)
K,X,J=shoot(hi)
assert K[0]>U
i,j=I[0],J[1]+X[1]
assert U*F('0.64580128546')<i<j<U*F('0.64580128548')
# exact outward decimal bounds
scale=10**16
def out(name,l,h):
    print(name,Decimal(l)/scale,Decimal(h)/scale)
out('I',i*scale//U,-(-j*scale//U))
out('B',isqrt(3*(i*scale)**2//(2*U**2)),isqrt(3*(j*scale)**2//(2*U**2))+1)
l=2*U**2*scale//(9*j*j)
h=-(-2*U**2*scale//(9*i*i))
assert scale*F('.532831235')<l<h<scale*F('.532831236')
out('kappa',l,h)
print('PASS integer enclosure')
