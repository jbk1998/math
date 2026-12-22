"""Cross-check reported rounded budgets without floating-point comparisons."""
import csv
from fractions import Fraction as Q
from math import comb
assert __debug__
N,n=768,10000
D=n*(1<<37)
table=list(csv.reader(open("verified.csv")))
assert len(table)==2*N
for m,rounded,expected in [(500,140,747),(1000,779,745)]:
    rows=[tuple(map(int,r)) for r in table if int(r[1])==m]
    assert sorted(r[0] for r in rows)==list(range(N))
    costs=sorted(r[2] for r in rows)
    U=[Q(t+2*n,D) for t in costs]
    L=[Q(t-2*n,D) for t in costs]
    b=Q(rounded,10**6)
    assert sum(u<=b for u in U)==sum(l<=b for l in L)==expected
    assert b-Q(1,10**6)<U[744]<=b
    assert sum(comb(N,r)*19**r for r in range(745,N+1))*200 <= 20**N
    assert sum(comb(N,r)*19**r for r in range(713))*200 <= 20**N
    forecast=Q(5328312354,10**10)*Q(m,n)**3
    inside=sum(9*forecast<=10*l<=10*u<=11*forecast for l,u in zip(L,U))
    assert inside==sum(10*l<=11*forecast and 10*u>=9*forecast for l,u in zip(L,U))
    print(m,'rounded budget',float(b),'within budget',expected,'of',N,'within ten percent',inside)
