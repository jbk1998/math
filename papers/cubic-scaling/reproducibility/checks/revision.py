"""Exact finite checks. Python 3.11+ standard library. Run with assertions."""
from fractions import Fraction as Q
from math import factorial as f, comb
from itertools import product
assert __debug__
# Verify normal-tail reserve via 1/sqrt(2pi)<2/5 (pi>25/8).
q=Q(4,3); z=Q(11,500)
u,v=Q(33,20),Q(151,50)
assert (Q(3,10)-4*z)**2*q>z*u**2 and (Q(3,10)+4*z)**2*q>z*v**2
def exp_lower(t,r):return sum(t**j/f(j) for j in range(r+1))
assert exp_lower(u*u/2,7)>Q(1000,257)
print('normal-tail upper, degree 7',float(Q(2,5)*Q(257,1000)*(1/u+1/v)))
assert Q(2,5)*Q(257,1000)*(1/u+1/v)<Q('0.0965')
# Evaluate the decreasing right sum with exact upper bounds rounded out at 25 places.
a=0;den=10**25
for i in range(1,501):
    t=Q(4*i,500)*q
    e=exp_lower(t,56)+t**57/f(57)/(1-t/58)
    a+=t*den//(e-1)
print('completion right sum lower',float(Q(4*a,500*den)))
assert 4*a>600*den
# Check the actual polynomial integral and first tail ratio.
c=Q(14,15); lam=(c+1/c)/2
def integral(poly):return sum(v*f(j)/lam**(j+1) for j,v in enumerate(poly))
terms=[(-c*c/48)**(j//2)/f(j//2) if not j%2 else 0 for j in range(7)]
A=integral(terms)
def r(k):return (c/lam)**k*f(k)/(lam*k*f(2*k))
assert r(4)/r(3)<Q(3,56)
print('cubic Taylor integral minus tail',float(A-r(3)*Q(56,53)))
assert A-r(3)*Q(56,53)>Q('0.962')
# Exact enumeration of a noncommuting two-step threshold example for Appendix N:
# U and V discrete winner increments ordered U>=V; R1 and R2 independent competing minima.
# All rectangle boundaries avoid atoms. Compare direct update with the two forms.
b=Q(1); y=Q(-7,4); z=Q(13,4)
pairs=[(Q(i),Q(j)) for i in range(-4,5) for j in range(-4,i+1)]
R=range(-5,7)
def update(p,r):
    a,d=p
    return min(b-d,r),min(-a,r)
def avg(xs):return Q(sum(xs),len(xs))
def T(h):return avg([r>h for r in R])
def C(p,x,w):return p[0]<=x and p[1]>w
out=avg([C(update(update(p,r),s),z,y) for p,r,s in product(pairs,R,R)])
s1=(T(y)-T(z))*avg([update(p,r)[0]<-y for p,r in product(pairs,R)])
s2=(T(b-z)-T(-y))*avg([p[0]<z-b for p in pairs])
tail=avg([C(p,z-b,y+b) for p in pairs])
rhs=lambda t:s1+T(z)*(s2+T(t)*tail)
print('N scalar test: direct, T(-y), rejected T(b-z)',out,rhs(-y),rhs(b-z))
assert out==rhs(-y) and out!=rhs(b-z)
# General-graph block choices with odd blocks, not needed to be even.
tests=0
for h in range(6,19,2):
    for k in range(2,min(h,6)):
        blocks=[list(range(i,min(i+k,h))) for i in range(0,h,k)]
        for parents in product([0,1],repeat=len(blocks)):
            picks={i:(i+(1 if (i%2)==p else -1))%h for s,p in zip(blocks,parents) for i in s}
            lost={i for i in picks if picks[picks[i]]!=i}
            assert len(lost)<=2*len(blocks)
            assert lost<={x for s in blocks for x in (s[0],s[-1])}
            tests+=1
print('mixed length block tests',tests)
print('PASS')
