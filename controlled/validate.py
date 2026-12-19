from pathlib import Path
import csv,json,sys,os,time,subprocess,gzip,hashlib,shutil,io
from functools import lru_cache
from collections import deque,Counter
D=Path(__file__).resolve().parent
R=D.parent
I=D/'inputs'; WORK=None
E=R/'decisions'
A=R/'followup/original'
sys.path.insert(0,str(E))
import common as c
from common import check,validate,indices,write,CERT,FEAS
SIZES={'public':360,'fleet':120,'nodes':3128}
TRIALS=25
BASE=json.loads((I/'baseline.json').read_text())
SCREEN={r['fingerprint']:r for r in c.csvrows(A/'input_screen.csv')}
OLD={}
for r in c.csvrows(A/'measurements.csv'):
    if r['raw'] in [CERT,FEAS]:OLD[r['fingerprint']]=r['raw']
def parts(s):
    p=list(map(int,s.split()[1:]))
    return list(zip(p[::2],p[1::2]))
PRACTICAL={}
it=iter((R/'results/scaling/scaling_manifest_practical.txt').read_text().splitlines())
for line in it:
    _,m,n,w,seed,u,l,fp=line.split()
    ss=parts(next(it));tt=parts(next(it))
    if fp in SCREEN:
        wd=c.grid(m)[0]
        PRACTICAL[fp]=(m,[a*wd+b for a,b in ss],[a*wd+b for a,b in tt],int(u),int(l))
check(len(PRACTICAL)==782,'practical manifest')
@lru_cache(500000)
def dist(m,src,dest,cap):
    if src==dest:return 0
    adj=c.grid(m)[1]
    q=deque([(src,0)]);seen={src}
    while q:
        x,d=q.popleft()
        if d>=cap:continue
        for y in adj[x]:
            if y==dest:return d+1
            if y not in seen:seen.add(y);q.append((y,d+1))
    raise RuntimeError(('unreachable witness edge',m,src,dest,cap))
def witness(m,starts,targets,u,row):
    f=row['witness']
    if row['raw']!=FEAS:
        check(not f,'unexpected witness')
        return
    where=starts.copy(); times=[0]*len(where);seen=set()
    for pair in f.split():
        i,j=map(int,pair.split('.'))
        check(0<=i<len(where) and 0<=j<len(targets) and j not in seen,'witness index')
        seen.add(j)
        times[i]+=dist(m,where[i],targets[j],u-1)
        where[i]=targets[j]
    check(len(seen)==len(targets) and max(times)<u,'witness cost')
def unpack(line,labels):
    cols=line.rstrip('\r\n').split(',')
    check(len(cols)==len(labels.split()),'columns',line[:160])
    return dict(zip(labels.split(),cols))
def timed(r):
    check(int(r['cpu'])==0 and float(r['ms'])>=0,'measurement')
    check(r['decision']==('undecided_timeout_postcheck' if float(r['ms'])>1000 else r['raw']),'deadline',r)
    check(r['raw'] in (CERT,FEAS,'root','no_plan') or r['raw'].startswith('undecided_'),'unknown solver result')
def nodecheck(r,job):
    fp,arm=job
    m,s,t,u,l=PRACTICAL[fp]
    check((fp,arm,u,l)==(r['fingerprint'],r['arm'],int(r['U']),int(r['L'])),'node input')
    timed(r)
    check(int(r['cuts'])==0 and int(r['iters'])<=1,'unexpected restart')
    check(arm[1]=='5' or r['raw']!='undecided_node_cap','uncapped limit')
    if r['raw'] in (CERT,FEAS):
        check(OLD.setdefault(fp,r['raw'])==r['raw'],'decision disagreement',fp)
    witness(m,s,t,u,r)
def publiccheck(r,name,trace):
    h,s,t,adj=indices(I/(name+'.txt'))
    ref=BASE[name]
    check(h==trace['header'] and r['name']==name and r['fp']==h[8]==ref['fp'],'public identity')
    check(r['baseline_U']==ref['U'] and r['L']==ref['L'] and r['cpu']==0,'baseline')
    check(r['overrun']==int(r['return_ms']>5000),'overrun')
    if r['valid']:
        check(sorted(sum(trace['routes'],[]))==sorted(t),'supplier assignment')
        u=validate(trace['path'],s,t,adj)
        check(u==r['U']==len(trace['path'])-1 and u>=ref['lr'],'supplier cost')
        check((u==ref['L'])==(r['effective']=='root'),'root')
        check(r['direct']==int(r['effective'] in (CERT,'root')),'direct')
        if r['effective'] in (FEAS,CERT,'root'):
            check(r['direct']==int(u==ref['lr']),'supplier threshold conflict',name)
        else:check(r['effective'].startswith('undecided'),'unknown threshold')
    else:check(r['effective']=='no_plan' and not r['direct'],'supplier failure')
def fleetcheck(r,job,path):
    name,mi,seed,a=job
    h,s,t,adj=indices(I/(name+'.txt'))
    check(h[1]==list(c.MAPS)[mi] and h[4:]==[str(seed),r['centers'],r['fill'],r['fingerprint']],'fleet inputs')
    u=int(r['U']);l=int(r['L'])
    timed(r)
    check(r['name']==name and r['arm']==a,'fleet id')
    if u>=0:
        check(u==validate(path,s,t,adj)==len(path)-1 and u>=l,'fleet plan')
        check((u==l)==(r['raw']=='root'),'fleet root')
    else:check(r['raw']=='no_plan' and not path,'missing plan')
    witness(h[1],s,t,u,r)
def save(path,raw):
    part=path.with_suffix('.tmp')
    part.write_bytes(gzip.compress(raw,compresslevel=2,mtime=0))
    part.replace(path)
def public(name,folder,src=I):
    import pilot,measure
    p=src/(name+'.txt')
    file=WORK/'trace.json'
    assert not file.exists()
    row=pilot.trial(p,file)
    result=measure.pilot_query(p,row,file,WORK)
    raw=file.read_bytes()
    if src==I:
        publiccheck(result,name,json.loads(raw))
        result.update(baseline_cert=BASE[name]['cert'],L_route=BASE[name]['lr'])
    save(folder/(name+'.json.gz'),raw)
    return result
def fleet(job,folder,smoke=False):
    name,mi,seed,arm=job
    path=WORK/'fleet.path'
    line=subprocess.check_output([R/'bin/placement','run',str(mi),str(seed),arm,path],text=True,timeout=900)
    r=unpack(line,'fingerprint centers fill U L supply_ms prep_ms raw decision ms nodes max_k cpu witness')
    r.update(name=name,arm=arm,map=list(c.MAPS)[mi],seed=seed)
    full=path.read_bytes()
    plan=[list(map(int,l.split())) for l in full.splitlines()]
    if smoke:
        h,s,t,adj=indices(E/'manifest/warehouse_41000.txt')
        check(r['fingerprint']==h[7] and [r['U'],r['L']]==h[5:7] and validate(plan,s,t,adj)==int(r['U']),'smoke')
        witness(h[1],s,t,int(r['U']),r)
    else:fleetcheck(r,job,plan)
    save(folder/(name+'.path.gz'),full)
    return r
NODECOLS='fingerprint arm U L raw decision ms nodes calls hits misses max_k hk_unknown iters cuts cpu witness'
def schedule(t):
    return json.loads((I/f'trial{t:02}.json').read_text())
