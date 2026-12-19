from pathlib import Path
from collections import Counter
from statistics import median
import csv, runpy
out=Path(__file__).resolve().parent
root=out.parent
def read(name):
    with (root/name).open(newline='') as f:
        return list(csv.DictReader(f))

grid=(root/'data/movingai-mapf/room-64-64-8/room-64-64-8.map').read_text().splitlines()[4:]
assert len(grid)==64 and len(grid[0])==64
manifest=(root/'results/holdout/holdout_manifest.txt').read_text().splitlines()
w,= [k for k,r in enumerate(manifest) if r.startswith('WIN room 10006 1 ')]
def positions(r):
    pairs=list(map(int,r.split()[1:]))
    return [y*64+x for y,x in zip(pairs[::2],pairs[1::2])]
starts, targets= map(positions,manifest[w+1:w+3])
assert len(starts)==30 and len(targets)==40
print(manifest[w])
p=(out/'plan.log').read_text()
q=(out/'query.log').read_text()
assert q.startswith(p)
assert p.strip().endswith('validated 491 318 318 8 '+manifest[w].split()[-1])
print('Both traces reproduce the same planning decisions. The C++ validator accepted both plans.')
def bfs(src):
    d={src:0}
    queue=[src]
    for u in queue:
        y,x=divmod(u,64)
        for yy,xx in [(y,x+1),(y,x-1),(y-1,x),(y+1,x)]:
            v=64*yy+xx
            if 0<=yy<64 and 0<=xx<64 and grid[yy][xx]=='.' and v not in d:
                d[v]=d[u]+1
                queue.append(v)
    return d
D=[bfs(src) for src in targets]
singles=[d[u] for d in D for u in starts]
pairs=[min(D[i][u],D[j][u])+D[i][targets[j]] for u in starts for i in range(40) for j in range(i)]
print('T=317 singles and pairs checked per assignment; number and maximum cost',len(singles),max(singles),len(pairs),max(pairs))
assert max(singles+pairs)<=317
plans=[]
for arm,U in [(1,491),(2,318)]:
    routes={}; costs={}; moves={}; assigned={}; tries={}
    for line in p.splitlines():
        tag,a,*r=line.split()
        if a!=str(arm):continue
        r=list(map(int,r))
        if tag=='target':assert targets[r[0]]==r[1]
        elif tag=='route':
            i,c,*route=r
            routes[i]=route; costs[i]=c
        elif tag=='step':
            t,i,u,v,g,d,e=r
            moves[t,i]=(u,v);assigned[t,i]=g
        elif tag=='try':
            t,i,u,v,d,nxt,now=r
            tries.setdefault((t,i),[]).append((u,v,d,nxt,now))
    assert len(moves)==U*30
    assert sorted(t for route in routes.values() for t in route)==list(range(40))
    for i,order in routes.items():
        u=starts[i]; cost=0
        for j in order:
            cost+=D[j][u]; u=targets[j]
        assert cost==costs[i]
    assert max(costs.values())==16
    plans.append(routes)
    loc=starts[:]; hit={}; idx=[0]*30
    for t in range(U+1):
        assert len(set(loc))==30
        for i,v in enumerate(loc):
            y,x=divmod(v,64)
            assert grid[y][x]=='.'
            if v in targets:hit.setdefault(targets.index(v),(t,i))
            if idx[i]<len(routes[i]) and targets[routes[i][idx[i]]]==v:idx[i]+=1
        if t==U:break
        new=[]
        for i,v in enumerate(loc):
            goal=routes[i][idx[i]] if idx[i]<len(routes[i]) else -1
            assert assigned[t+1,i]==goal
            x,y=moves[t+1,i]
            assert x==v and abs(x//64-y//64)+abs(x%64-y%64)<=1
            new.append(y)
        assert all(not (new[i]==loc[j] and new[j]==loc[i]) for i in range(30) for j in range(i))
        loc=new
    assert len(hit)==40 and max(t for t,i in hit.values())==U
    print('Seed',('A','B')[arm-1],'plan length',U,'longest assigned route before execution', max(costs.values()),'independent checks PASS')
    print('Last four target -> (step, robot), zero-based IDs',sorted(hit.items(),key=lambda x:x[1])[-4:])
    if arm==2:
        assert not routes[24] and [hit[g] for g in (15,22,21)]==[(294,24),(300,24),(318,24)]
        assert sum(t<=16 for t,i in hit.values())==37
        assert targets[17]==1493 and targets[15]==1685
        assert grid[24][20:23]=='@.@'
        assert all(assigned[t,2]==17 and assigned[t,6]==15 for t in range(7,319))
        for t in range(7,319):
            a,b=(1557,1493) if t%2 else (1621,1557)
            assert moves[t,2]==(a,3178-a) and moves[t,6]==(b,3050-b)
            assert tries[t,2][0][1]==b and tries[t,6][0][1]==a
        print('Robots 2 and 6, positions at t=6 to 318 alternate ((24,21),(23,21)) and ((25,21),(24,21)). Both first choices exchange positions at each of 312 transitions. No swap executed.')
        print('Targets covered through t=16:',sum(t<=16 for t,i in hit.values()),'out of 40. Robot 24 has no assigned waypoints.')
print('Identical routes for Seed A and Seed B:',plans[0]==plans[1])
trail=q[len(p):].strip().splitlines()
branches=[line for line in trail if line.startswith('branch ')]
assert branches==[f'branch 0 {i} {i+1}' for i in range(20)]
assert trail[20]=='hk_limit 0 20 21' and trail[-1]=='query undecided_hk_limit 21'
print('T=317: all 20 accepted branches were for robot 0. First over-limit request (robot, target, requested size):',trail[20],'. Result:',trail[-1])
replay=runpy.run_path(str(out/'replay.py'))['replay']
for name in ['primary','shared']:
    file='results/holdout/holdout_raw_'+name+'.csv'
    r=read(file)
    k,=[i for i,x in enumerate(r) if (x['map'],x['seed'],x['win'])==('room','10006','1')]
    late=[i for i,x in enumerate(r) if x['censored']=='1']
    queue=[i for i in late if float(r[i]['queue_ms'])>1000*float(r[i]['U'])]
    assert min(late)>k and queue==late
    print(name,'outlier row (1-based)',k+1,'cached ms',r[k]['judge_ms'],'cold recheck ms',r[k]['cold_judge_ms'],'outlier late?',r[k]['censored'])
    print('Late rows',len(late),'before or at outlier',sum(i<=k for i in late),'already late in queue',len(queue),'late in retrospective replay',len(replay(root/file)[1]['censored']))
    print('Late classifications',dict(Counter(r[i]['judge_outcome'] for i in late)))
    print('Largest service time on a late row, ms',max(float(r[i]['judge_ms']) for i in late))
a,b=[{x['name']:x for x in read('results/revision/phase1_holdout337_'+t+'_1s.csv')} for t in ['care','cpsat_pruned']]
assert a.keys()==b.keys() and len(a)==337
common=[n for n in a if not any(z[n]['effective_outcome'].startswith('undecided') for z in [a,b])]
for ss in (list(a),common):
    print('n',len(ss),'CARE faster',sum(float(a[n]['total_ms'])<float(b[n]['total_ms']) for n in ss),'median total ms',*[median(float(z[n]['total_ms']) for n in ss) for z in [a,b]],'matching outcomes',sum(a[n]['effective_outcome']==b[n]['effective_outcome'] for n in ss))
print('Remaining cases where CARE did not return first',[(n,a[n]['effective_outcome'],b[n]['effective_outcome']) for n in a if float(a[n]['total_ms'])>=float(b[n]['total_ms'])])
calls=read('decisions/data/budget.csv')
for ms in ('50','100','250','500'):
    certs=[]
    for arm in ('care','cp'):
        ns=[]
        for trial in ('1','2','3'):
            xs=[row for row in calls if row['ms']==ms and row['cohort']!='d' and row['trial']==trial and row['arm']==arm]
            assert {row['name'] for row in xs}==set(a) and len(xs)==337
            ns.append(sum(row['effective_outcome']=='certified_by_route_relaxation' for row in xs))
        certs.append(ns)
    print(ms,'ms CARE, CP-SAT certificate counts over 3 trials',certs)
print('1 s reference CARE, CP-SAT certificate counts',[sum(x['effective_outcome']=='certified_by_route_relaxation' for x in data.values()) for data in (a,b)])
for solver in ('care','cpsat_pruned'):
    rows=read('results/revision/phase1_hard172_'+solver+'_1s.csv')
    print('Hard',solver,len(rows),dict(Counter(row['effective_outcome'] for row in rows)))
