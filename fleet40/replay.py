from pathlib import Path
import csv,json,re
from functools import lru_cache
from collections import deque
A=Path(__file__).resolve().parent
ROOT=A.parent
M=A/'manifest'
D=A/'data'
W=A/'raw'
def read(f):return json.loads(f.read_text())
def source(r):return A/'inputs'/(r['name']+'.txt')
MAPS = {
    k: ROOT / p
    for k, p in re.findall(
        r'\{"(\w+)", "(data/movingai-mapf/[^"]+\.map)"\}',
        (ROOT / "src/coverage_lacam2_phase4.cpp")
        .read_text()
        .split("static const HoldoutMapDef HOLDOUT_MAPS[4] = {")[1]
        .split("};")[0],
    )
}


def check(ok, *err):
    if not ok:
        raise RuntimeError(" ".join(str(e) for e in err))


def csvrows(f):
    with f.open() as fp:
        return list(csv.DictReader(fp))


def parse(f):
    head, pos, tgt = f.read_text().splitlines()

    def pairs(l):
        a = list(map(int, l.split()[1:]))
        return list(zip(a[::2], a[1::2]))

    return head.split(), pairs(pos), pairs(tgt)


@lru_cache(None)
def grid(m):
    lines = MAPS[m].read_text().splitlines()
    w = int(lines[2].split()[-1])
    cells = {y * w + x for y, l in enumerate(lines[4:]) for x, c in enumerate(l) if c not in "T@"}
    adj = {
        i: {
            v
            for v in (i - 1, i + 1, i - w, i + w)
            if v in cells and abs(i // w - v // w) + abs(i % w - v % w) == 1
        }
        for i in cells
    }
    return w, adj


def indices(f):
    h, s, t = parse(f)
    w, adj = grid(h[1])
    x = [y * w + c for y, c in s]
    y = [j * w + c for j, c in t]
    check(len(set(x)) == len(x) and len(set(y)) == len(y) and all(i in adj for i in x + y), "inputs", f)
    return h, x, y, adj


def validate(path, s, t, adj):
    check(len(path) > 0 and path[0] == s, "start")
    todo = set(t)
    for h, q in enumerate(path):
        check(len(q) == len(s) == len(set(q)) and all(v in adj for v in q), "vertices", h)
        if h:
            edges = set(zip(path[h - 1], q))
            check(
                all(x == y or (y in adj[x] and (y, x) not in edges) for x, y in edges), "move or swap", h
            )
        todo.difference_update(q)
        if not todo:
            return h
    raise ValueError("missing targets")


def pack(graph,starts,targets,plan=()):
    vs=sorted(graph)
    vid={v:i for i,v in enumerate(vs)}
    ed=[]
    for v in vs:
        for u in sorted(graph[v]):
            check(v in graph[u],'asymmetric')
            if u>v:ed.append((vid[v],vid[u]))
    check(len(set(starts))==len(starts) and len(set(targets))==len(targets),'duplicate')
    def enc(z):return ' '.join(str(vid[v]) for v in z)
    return '\n'.join([f'{len(vs)} {len(ed)} {len(starts)} {len(targets)} {len(plan)}',*(f'{x} {y}' for x,y in ed),enc(starts),enc(targets),*(enc(x) for x in plan)])+'\n'
def distance(s,v,adj,T):
    if s==v:return 0
    q=deque([(s,0)]);seen={s}
    while q:
        x,d=q.popleft()
        if d>=T:continue
        for a in adj[x]:
            if a==v:return d+1
            if a not in seen:seen.add(a);q.append((a,d+1))
    raise ValueError('unreachable witness step')
def audit(r):
    lines=[json.loads(x) for x in (W/(r['name']+'.route')).read_text().splitlines()]
    a=lines.pop();lo,hi=r['lo'],r['hi']
    h,s,t,adj=indices(source(r))
    check(a['fp']==h[7]==r['fp'],'bad fp')
    for i,q in enumerate(lines):
        T=q['T'];check(lo<hi and T==(lo+hi)//2,'midpoint')
        sat=q['raw']=='relaxation_feasible'
        if sat:
            check(len(q['routes'])==500 and sorted(k for l in q['routes'] for k in l)==list(range(500)),'coverage')
            for start,seq in zip(s,q['routes']):
                p=[start]+[t[j] for j in seq]
                check(sum(distance(x,y,adj,T) for x,y in zip(p,p[1:]))<=T,'invalid route')
        if q['t_ms']<=30000 and sat:hi=T
        elif q['t_ms']<=30000 and q['raw']=='certified_by_route_relaxation':lo=T+1
        else:check(i==len(lines)-1 and a['term'].startswith('undecided'),'failed stop')
        check((lo,hi)==(q['lo'],q['hi']),'bracket')
    check((lo,hi)==(a['lo'],a['hi']) and (lo==hi)==(a['term']=='exact'),'bad interval')
    return dict(name=r['name'],initial_lo=r['lo'],initial_hi=r['hi'],U=r['U'],queries=len(lines),max_k=max([0]+[q['max_k'] for q in lines]),**a)
def parse_net(net):
    it=iter(net.read_text().splitlines())
    v,e,n,w,k=map(int,next(it).split());adj={i:set() for i in range(v)}
    for _ in range(e):
        x,y=map(int,next(it).split());check(0<=x<y<v and y not in adj[x],'edge')
        adj[x].add(y);adj[y].add(x)
    def line(size):
        row=list(map(int,next(it).split()))
        check(len(row)==len(set(row))==size and set(row)<=adj.keys(),'network row')
        return row
    s,t=line(n),line(w);p=[line(n) for _ in range(k)]
    check(next(it,None)==None,'network EOF')
    return adj,s,t,p
def replay(path,s,t,adj,T):
    check(len(path)==T+1 and s==path[0],'start or horizon')
    outstanding=set(t);first=None
    for h,step in enumerate(path):
        check(len(set(step))==len(s)==len(step) and set(step)<=adj.keys(),'vertex capacity')
        if h:
            moves=dict(zip(path[h-1],step))
            for a,b in moves.items():
                check(a==b or (b in adj[a] and moves.get(b)!=a),'swap or teleport')
        outstanding.difference_update(step)
        if not outstanding and first is None:first=h
    check(first is not None and validate(path,s,t,adj)==first,'coverage')
    return first
def load(name,tag):
    a=read(W/(name+'.'+tag+'.meta'));qs=[]
    for l in (W/(name+'.'+tag)).read_text().splitlines():
        if not l.strip():continue
        try:qs.append(json.loads(l))
        except json.JSONDecodeError:
            if a['rc']==0:raise
    return a,qs
def query_audit(q,g,T,limit,prior):
    adj,s,t,_=g
    check(q['T']==T and prior<=q['accept_ms']<=q['total_ms']+.0001,'query timing')
    check(q['raw'] in ['sat','unsat','build_timeout','solve_timeout'],'outcome')
    expected=q['raw'] if q['accept_ms']<=limit and q['raw'] in ['sat','unsat'] else 'unknown'
    check(q['decision']==expected,'late acceptance')
    if q['raw']=='sat':
        check(replay(q['path'],s,t,adj,T)==q['cost'],'invalid plan cost')
    else:check(q['cost']==-1 and q['path']==[],'unexpected witness')
    return expected
def reference(r):
    name=r['name'];opt=r['opt'];rec=dict(r);g=parse_net(M/(name+'.net'))
    check(not g[3] and opt>0,'unhinted reference')
    wall=0;passed=True
    for T,tag,want in [(opt,'yes','sat'),(opt-1,'no','unsat')]:

        a,qs=load(name,tag)
        wall+=a['wall_ms']
        dec='worker_error'
        if a['rc']==0 and len(qs)==1:
            q=qs[0];dec=query_audit(q,g,T,120000,0)
            if dec!=want or (dec=='sat' and q['cost']!=opt):passed=False
        else:passed=False
        rec[tag]=dec
    return dict(**rec,wall_ms=round(wall,4),passed=int(passed),result='PASS' if passed else 'failed')
def fleet_case(r,rel):
    name=r['name'];lo=int(rel['lo']);hi=r['U'];lower=lo;upper=int(rel['hi'])
    check(name==rel['name'] and r['lo']<=lower<=upper<=r['hi']<=hi and r['fp']==rel['fp'],'phase 0 row')
    g=parse_net(M/(name+'.net')); adj,s,t,p=g
    check(replay(p,s,t,adj,hi)==hi,'bad U60')
    header,osrc,otgt,graph=indices(source(r));v=sorted(graph)
    check(header[7]==r['fp'] and (M/(name+'.net')).read_text()==pack(graph,osrc,otgt,read(M/(name+'.json'))),'wrong flow instance')
    prior=lo==hi
    if prior:
        qs=[];a={'rc':0,'wall_ms':0.0}
    else:

        a,qs=load(name,'fleet')
        check(qs or a['rc']!=0,'empty report')
    T=hi-1;prev=0;stop='prior' if prior else 'budget'
    for i,q in enumerate(qs):
        check(lo<hi,'extra query')
        dec=query_audit(q,g,T,60000,prev)
        if q['raw']=='sat':
            rawpath=[[v[j] for j in row] for row in q['path']]
            check(replay(rawpath,osrc,otgt,graph,T)==q['cost']>=lo,'bad path on original grid')
        if dec=='sat':hi=q['cost']
        if dec=='unsat':lo=T+1
        if dec=='unknown':
            check(i+1==len(qs),'resumed after unknown')
            stop='late' if q['raw'] in ['sat','unsat'] else q['raw']
        check((q['lo'],q['hi'])==(lo,hi) and lo<=hi,'bounds')
        T=(lo+hi)//2
        prev=q['total_ms']
    if a['rc']!=0:stop='worker_error'
    elif not prior and lo==hi:stop='proven'
    u=r['U']
    wall=a['wall_ms'];side=float(rel['wall_ms'])
    vals={k:round(sum(x[k] for x in qs),4) for k in ['build_ms','solve_ms','extract_ms','validate_ms']}
    return dict(name=name,fp=r['fp'],map=r['map'],seed=r['seed'],U60=u,rel_lo=lower,rel_hi=upper,
        b=lo,u=hi,proven=int(lo==hi),prior=int(prior),new_proof=int(not prior and lo==hi),
        improved=int(hi<u),supplier_gap_lo=u-hi,supplier_gap_hi=u-lo,collision_gap_lo=max(0,lo-upper),
        collision_gap_hi=hi-lower,term=stop,rc=a['rc'],queries=len(qs),sat=sum(q['decision']=='sat' for q in qs),
        unsat=sum(q['decision']=='unsat' for q in qs),**vals,
        rss_mib=max((q['rss_mib'] for q in qs),default=None),worker_ms=round(prev,4),wall_ms=wall,
        base_ms=r['base_ms'],reseed_ms=r['reseed_ms'],prepass_ms=side,
        accounted_ms=round(r['base_ms']+r['reseed_ms']+side+wall,4))
from reproduce import read_cases,render
def identical(actual,row):
    for k,v in actual.items():
        check(row[k]==('' if v is None else str(v)),row['name'],k)
def main():
    stats=read_cases()
    for filename,body in render(stats).items():
        check((A/'generated'/filename).read_text()==body,'paper table',filename)
    controls=read(M/'reference.json')
    refs={x['name']:int(x['OPT']) for x in csvrows(ROOT/'results/pilot/d2_route_gap.csv')}
    refs.update({'bridge_'+x['length']+'_'+x['pattern']:int(x['OPT']) for x in csvrows(ROOT/'results/analysis/collision_gap_stress.csv')})
    refs.update({'star_'+x['m']:int(x['OPT']) for x in csvrows(ROOT/'results/analysis/collision_gap_star.csv')})
    check(len(refs)==112 and {x['name']:x['opt'] for x in controls}==refs,'reference optima')
    for r,z in zip(controls,csvrows(D/'gate.csv'),strict=True):
        identical(reference(r),z)
    print('112 paired reference checks passed')
    trials=csvrows(D/'attempts.csv')
    for r,rel,q in zip(read(M/'fleet.json'),csvrows(D/'route.csv'),csvrows(D/'flow.csv'),strict=True):
        name=r['name']
        h,s,t,adj=indices(source(r))
        steps=[a for a in trials if a['name']==name]
        u=int(h[5]);plans=[(-1,u)]
        for i,x in enumerate(steps):
            check(i==int(x['index']) and float(x['start_ms'])<60000,'restart index',name)
            v=int(x['candidate'])
            if 0<=v<u and float(x['ready_ms'])<=60000:
                u=v;plans.append((i,u))
            check(u==int(x['best']),'checkpoint',name,i)
        with (A/'reseed'/(name+'.paths')).open() as f:
            for i,k in plans:
                check(f.readline().split()==[str(i),str(k)],'trajectory header')
                trajectory=[list(map(int,f.readline().split())) for _ in range(k+1)]
                check(replay(trajectory,s,t,adj,k)==k,'trajectory',name,i)
            check(not f.read().strip(),'trailing trajectory')
        check(u==r['U'] and read(M/(name+'.json'))==trajectory,'incumbent',name)
        identical(audit(r),rel)
        identical(fleet_case(r,rel),q)
    print('40 initial plans, reseeding checkpoints, routing brackets and flow transcripts verified')
    print('Tables S21 and S22 match the records')
if __name__=='__main__':main()
