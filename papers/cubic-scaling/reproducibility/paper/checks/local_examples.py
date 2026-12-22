"""Exact small checks for the quantitative and undirected arguments.
These check finite reductions. They cannot validate a limiting theorem.
"""
from fractions import Fraction as F
from itertools import product
assert __debug__

# Degree bound 4 gives rational box updates, even on these degree-2 examples.
def local(c,steps):
    def totals(x):
        a,b,h,i=x
        return a+b,h+i,a+h,b+i
    def update(z,w):
        x,y=z[:4],z[4:]
        a,b,h,i=w[4:]
        costs=(a+h,a+i,b+h,b+i)
        return tuple(max(0,min(1,u+(v-t/2)/2)) for u,v,t in zip(x,c,costs))+tuple(
            max(0,min(2,u+(t-1)/4)) for u,t in zip(y,totals(w[:4])))
    z=(F(0),)*8
    sums=[F(0)]*4
    for _ in range(steps):
        u=tuple(map(F,update(z,z)))
        z=tuple(map(F,update(z,u)))
        sums=[a+b for a,b in zip(sums,u)]
    x=[t/steps for t in sums]
    loads=totals(x)
    trim=[v/max(1,loads[i//2],loads[2+i%2]) for i,v in enumerate(x)]
    assert max(totals(trim))<=1
    assert sum(x)-sum(trim)<=sum(max(0,t-1) for t in loads)
    value=sum(a*b for a,b in zip(c,trim))
    gap=max(c[0]+c[3],c[1]+c[2])-value
    assert 0<=gap<=F(3*2*4,steps)
    return gap
gaps=[local(c,128) for c in product(map(F,(0,'1/2',1)),repeat=4)]
print('bipartite exact fractional updates and trimming',len(gaps),'arrays of size 2')
# Labels 0,...,7. Enumerate all complete-graph perfect matching pairs.
def perfect(vertices):
    if not vertices:
        yield {}
        return
    i=vertices[0]
    for j in vertices[1:]:
        for rest in perfect([k for k in vertices if k not in (i,j)]):
            yield {**rest,i:j,j:i}
n=8
parents=list(perfect(list(range(n))))
assert len(parents)==105
count=0
for a,b in product(parents,repeat=2):
    labels=set(range(n))
    blocks=[]
    cuts=0
    while labels:
        v=min(labels)
        path=[]
        while v in labels:
            path.append(v)
            labels.remove(v)
            v=(a if len(path)%2 else b)[v]
        assert v==path[0] and len(path)%2==0
        if len(path)<=4:
            blocks.append(path)
        else:
            blocks.extend(path[j:j+2] for j in range(0,len(path),2))
            cuts+=len(path)//2
    for choice in product((a,b),repeat=len(blocks)):
        proposed={v:p[v] for block,p in zip(blocks,choice) for v in block}
        mutual={v:u for v,u in proposed.items() if proposed[u]==v}
        assert all(mutual[v]==u and v!=u for u,v in mutual.items())
        assert n-len(mutual)<=2*cuts
        count+=1
print('undirected mutual-choice bound',len(parents)**2,'parent pairs,',count,'block choices at order 8')

