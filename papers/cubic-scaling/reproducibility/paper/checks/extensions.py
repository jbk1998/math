"""Exact arithmetic comparisons. Run with standard Python, without -O."""
from fractions import Fraction as F
from math import factorial as fac
assert __debug__
def test(name, check, val=None):
    assert check, name
    print("pass",name,"" if val is None else str(val))
q=F(4,3)
z=F(22,1000)
x1,x2=F(165,100),F(302,100)
for sign,lower in [(-1,x1),(1,x2)]:
    a=F(3,10)+sign*4*z
    test("normal argument > "+str(lower),a>0 and a*a*q>z*lower**2)
test("upper exponential envelope",sum((x1*x1/2)**j/fac(j) for j in range(8))*F('0.257')>1)
tail=F('0.4')*F('0.257')*(1/x1+1/x2)
test("normal tail comparison",tail<F('0.0965'),tail)
m=F('1.083')
test("sufficient supply",F('1.20')*(1-F('0.0965'))>m)
test("exit reserve",m*F('0.508')>F('0.55'))
beta=1-F(sum(i*i for i in range(1,17)),16**3)
test("eligible bin average",beta==F(325,512))
test("rate reserve",F('0.0219')*F('0.36')*beta>F('0.005'))
den=F('0.005')*F('0.55')**3
test("refined constant",F(22,7)**2/6/den<1980,F(22,7)**2/6/den)
test("radial alternative",F('2.01')/den<2420)
test("collision exponent algebra",(F(2,3)**2/4)==F(1,9))
c=F(14,15)
lam=(c+1/c)/2
w=c*c/48
gap=sum((-w)**j*fac(2*j)/(fac(j)*lam**(2*j+1)) for j in range(4))-F(56,53)*c**3/(360*lam**4)
test("integrated survival",gap>F('0.962'),gap)
def bound(u):
    assert 0<=u<=F(1,5)
    return sum(u**j/j for j in range(1,13))+u**13/(13*(1-u))
for size,reserve,limit in [(180,3,F('0.250')),(226,6,F('0.264'))]:
    counts=[sum(start<=i<start+99 for start in range(size)) for i in range(size+98)]
    assert counts==[min(i+1,99,size,size+98-i) for i in range(size+98)]
    assert sum(counts)==99*size
    estimate=bound(F(1,5))/2+F(reserve,size)+sum(bound(F(t,999-i)) for i,t in enumerate(counts))/size
    test("rectangle a="+str(size),estimate<limit,int(estimate*10**9)+1)
# e^-3<.05 and .095/2+.095^2/8000+e^-6<.05
pos=lambda x:sum(F(x**j,fac(j)) for j in range(31))
test("first confidence",1/pos(3)<F(1,20))
u=F('0.095')
test("joint confidence",u/2+u*u/8000+1/pos(6)<F(1,20))
print("Only the displayed arithmetic is tested. Rectangle outputs are upper bounds in billionths.")
