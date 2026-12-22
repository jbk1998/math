import csv,collections,sys,math
from fractions import Fraction as Q
D=10000*(1<<37)
f=collections.defaultdict(list)
for row in csv.reader(open("prices.csv")):
    i,p,x,r,b,u,v=map(int,row)
    f[i].append((p,x,r))
for a in csv.DictReader(open('brackets.csv')):
    i=int(a['index']);m=int(a['quota']);d=Q(m,10000);z=d*100
    budget=Q(5328312354,10**10)*d**3*(1+3/z+20/z**2)
    cap=math.floor(budget*D)-20000
    if a['budget_status']!='unresolved':continue
    below=max(p for p,x,r in f[i] if x<m);above=min(p for p,x,r in f[i] if x>=m)
    print(i,m,cap,below,above)
