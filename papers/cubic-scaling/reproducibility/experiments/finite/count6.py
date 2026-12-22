import csv, math
from fractions import Fraction as F
assert __debug__
with open("confirm_1000_6.csv") as f:
    rows=list(csv.DictReader(f))
N=256
assert len(rows)==N and [int(r['seed']) for r in rows]==list(range(N))
assert all(int(r["n"])==1000 and r['t0']=='100' for r in rows)
for field in ['stable','lower','upper','both']:
    print(field,sum(r[field]=='True' for r in rows),'of',N)
k=sum(r['both']=='True' for r in rows)
def tail(p):
    return sum(math.comb(N,j)*p**j*(1-p)**(N-j) for j in range(k,N+1))
a=tail(F(19,20))
print('P_0.95(X>=k)',float(a),'reject at 1%',a<F(1,100))
print('failed indices',[r['seed'] for r in rows if r['both']!='True'])
print('minimum lower, maximum upper',min(float(r['lower_ratio']) for r in rows),max(float(r['upper_ratio']) for r in rows))
