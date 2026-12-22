from pathlib import Path
import csv
x=Path('analyze.py').read_text()
x=x.replace("out={};intervals=[]","""out={};intervals=[]
hard={}
for z in csv.reader(open('final.csv')):
 i,m,L,U,c,k=map(int,z[:6])
 assert L<=c==k<=U and (i,m) not in hard
 hard[(i,m)]=c
assert len(hard)==N*2""").replace('        l=max(Q(lo','        assert lo<=hard[i,m]<=hi\n        lo=hi=hard[i,m]\n        l=max(Q(lo')
x=x.replace("'brackets.csv'","'tight-bounds.csv'").replace("'bounds.json'","'population.json'")
exec(x)
