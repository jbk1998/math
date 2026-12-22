"""Integer checks for Appendix O. Uses verified rounding brackets in the archive."""
from csv import reader
from fractions import Fraction as F
from math import comb
from pathlib import Path
assert __debug__
# Read the same verified input from the unpacked study in this repository.
with (Path(__file__).resolve().parents[1]/'experiments'/'budget'/'verified.csv').open(newline='') as f:
    rows=[tuple(map(int,r)) for r in reader(f)]
N=768; n=10000; tol=2*n
assert len(rows)==2*N
def binleft(k,p):
    a,b=p.numerator,p.denominator
    return F(sum(comb(N,i)*a**i*(b-a)**(N-i) for i in range(k+1)),b**N)
conf=F(1,500*N)
rank=binleft(712,F(19,20))+1-binleft(744,F(19,20))
total=2*(rank+3*F(1,200)+N*conf)
assert total<F(1,20)
print('Combined failure probability at most',float(total))
assert binleft(698,F(19,20))<=conf<binleft(699,F(19,20))
for m,k,cap,delta in [(500,188,321,547),(1000,355,545,288)]:
    assert sorted(a[0] for a in rows if a[1]==m)==list(range(N))
    costs=sorted(a[2] for a in rows if a[1]==m)
    assert costs[0]>tol
    L=[a-tol for a in costs]; U=[a+tol for a in costs]
    # A common center must be at least max(L)/1.1 and at most min(U)/0.9
    best=max(sum(9*l<=11*u for l in L[i:]) for i,u in enumerate(U))
    assert best==k
    # Second implementation by a sweep over the endpoints of feasible centers
    intervals=[(9*l,11*u) for l,u in zip(L,U)]
    assert max(sum(a<=v<=b for a,b in intervals) for v,_ in intervals)==k
    tail=binleft(k,F(cap,1000));assert tail<=conf
    # If a window can intersect 699 brackets the least relative tolerance
    # is attained on a consecutive block because both endpoint lists are sorted.
    width=min(F(l-u,l+u) for l,u in zip(L[698:],U))
    assert width>F(delta,1000)
    kappa0=F(532831235,10**9);kappa1=kappa0+F(1,10**9)
    D=n*(1<<37)
    base=D*F(m,n)**3
    hit=sum(9*kappa1*base<=10*l and 10*u<=11*kappa0*base for l,u in zip(L,U))
    assert hit==sum(9*kappa0*base<=10*u and 10*l<=11*kappa1*base for l,u in zip(L,U))
    print('quota',m,'bare cubic hits',hit,'maximum possible empirical hits',best)
    print('10 percent ceiling',cap/1000,'exact tail rounded',float(tail))
    print('minimum feasible relative tolerance for 699 brackets',float(width))
print('Exact tests passed. Conditional on input brackets and the sampling model.')
