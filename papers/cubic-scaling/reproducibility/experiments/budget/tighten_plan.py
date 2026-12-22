from collections import defaultdict
import csv
r=defaultdict(list)
for row in csv.reader(open('prices.csv')):
 i,*z=map(int,row)
 r[i].append(z)
upper={(int(a),int(i)):int(u) for i,a,x,u,*_ in csv.reader(open('witnesses.csv')) if int(x)}
for i in range(768):
 rec=[i]
 for m,j in [(500,4),(1000,5)]:
    a=r[i];L,p=max((z[2]+z[0]*(m-z[1]),z[0]) for z in a)
    U=min(a[0][j],upper.get((m,i),10**18))
    rec.extend([p,L,U])
 print(*rec)
