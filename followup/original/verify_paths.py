from pathlib import Path
import csv
from collections import defaultdict,deque
from functools import lru_cache
h=Path(__file__).resolve().parent
grids=dict(warehouse='warehouse-10-20-10-2-1',room='room-64-64-8',random='random-64-64-20',den520d='den520d')
def points(s):
    a=list(map(int,s.split()[1:]))
    return list(zip(a[::2],a[1::2]))
@lru_cache(None)
def board(m):
    g=grids[m]; grid=(Path('data/movingai-mapf')/g/(g+'.map')).read_text().splitlines()[4:]
    return {(i,j) for i,row in enumerate(grid) for j,c in enumerate(row) if c not in '@T'}
@lru_cache(200000)
def cost(m,source,dest,limit):
    b=board(m); q=deque([(source,0)]);seen={source}
    while q:
        (i,j),d=q.popleft()
        if (i,j)==dest:return d
        if d>=limit:continue
        for u in ((i-1,j),(i+1,j),(i,j+1),(i,j-1)):
            if u not in seen and u in b:q.append((u,d+1));seen.add(u)
    raise ValueError((m,source,dest,limit))
lines=iter(Path('results/scaling/scaling_manifest_practical.txt').read_text().splitlines())
cases={}
for s in lines:
    _,m,n,w,seed,u,l,f=s.split()
    start=points(next(lines));target=points(next(lines))
    if int(l)<int(u):cases[f]=(m,start,target,int(u)-1)
count=0
for t in csv.DictReader((h/'measurements.csv').open()):
    if t['raw']!='relaxation_feasible':continue
    m,st,tg,bound=cases[t['fingerprint']]
    x=st.copy();sums=[0]*len(st);seen=set()
    for e in t['witness'].split():
        i,j=map(int,e.split('.'))
        assert 0<=i<len(st) and 0<=j<len(tg) and j not in seen
        seen.add(j);sums[i]+=cost(m,x[i],tg[j],bound);x[i]=tg[j]
    assert len(seen)==len(tg) and max(sums)<=bound,t
    count+=1
print('Independent grid BFS replay passed:',count,'relaxation witnesses')
