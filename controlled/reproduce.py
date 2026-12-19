from validate import *
from statistics import median
from argparse import ArgumentParser
from collections import defaultdict
arg=ArgumentParser()
arg.add_argument('--write',type=Path)
args=arg.parse_args()
assert __debug__, 'Run Python without -O'
data=D/'data'
def read(path):
    return c.csvrows(path)
def num(x,k):return int(x[k])
def ok(r):return r['decision'] in ('root',CERT,FEAS)
def label(r):return r['map']+'_s'+r['seed']+'_w'+r['win']
def count(g,k):return sum(num(r,k) for r in g)
def sec(g,k):return round(sum(float(r[k] or 0) for r in g)*.001,3)
def med(g,k):return median(float(r[k]) for r in g)
def span(v):
    return str(min(v)) if min(v)==max(v) else str(min(v))+'--'+str(max(v))
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def emit(file,text):
    p=D/'generated'/file
    if args.write:
        args.write.mkdir(exist_ok=True,parents=True)
        (args.write/file).write_text(text)
    else:assert p.read_text()==text,p
files=json.loads((data/'trace_index.json').read_text())
assert len(files)==12000
for d in set(files.values()):assert sha(D/'paths'/(d+'.gz'))==d
safe={fp for fp,r in SCREEN.items() if r['pair_compatible_21']=='0'}
assert len(safe)==687
rev=R/'results/revision'
sup={label(x):x for x in read(rev/'phase2_sup_seed_ab.csv')}
assert len(sup)==360
best={}
for path in sorted(rev.glob('phase2_sup_*.csv')):
    for r in read(path):
        assert r['plan_valid']=='1'
        k=label(r)
        best[k]=min(best.get(k,10**9),num(r,'U_sup'),num(r,'final_U'))
unknown={label(x) for x in read(rev/'phase3_holdout6_exact.csv')}
assert len(unknown)==6
for k,b in BASE.items():
    assert b['U']==num(sup[k],'U_sup') and b['cert']==num(sup[k],'direct_cert')
    assert (best[k]>b['lr'])==(k in unknown) and best[k]>=b['lr']
ref={n:{(num(r,'trial'),r['arm']):r for r in read(data/(n+'_totals.csv'))} for n in SIZES}
def match(n,t,a,**d):
    q=ref[n][t,a]
    assert set(q)-{'trial','arm','study'}==set(d)
    for k,v in d.items():assert abs(float(q[k])-v)<1e-6,(n,t,a,k,v,q[k])
metrics=[]; fleet={}; seen={}; node={}; nrows=0
for t in range(1,26):
    sched=schedule(t)
    for name,jobs in sched.items():
        key=f'{t:02}-{name}'
        with gzip.open(data/(key+'.csv.gz'),'rt') as f:g=list(csv.DictReader(f))
        assert len(g)==len(jobs)==SIZES[name]
        arms=defaultdict(dict)
        for i,(r,j) in enumerate(zip(g,jobs)):
            assert num(r,'trial')==t and num(r,'index')==i and r['cpu']=='0'
            nrows+=1
            if name=='public':
                with gzip.open(D/'paths'/(files[key+'/'+j+'.json.gz']+'.gz')) as f:trace=json.load(f)
                v=dict(r)
                for k in ('baseline_U','L','cpu','valid','overrun','direct','U'):
                    if v[k]!='':v[k]=int(v[k])
                v['return_ms']=float(v['return_ms'])
                publiccheck(v,j,trace)
                assert num(r,'baseline_cert')==BASE[j]['cert']
                continue
            if name=='nodes':
                nodecheck(r,j);k=j[0]
            else:
                k=(r['map'],r['seed'])
                with gzip.open(D/'paths'/(files[key+'/'+j[0]+'.path.gz']+'.gz')) as f:
                    plan=[list(map(int,line.split())) for line in f]
                fleetcheck(r,j,plan)
                if ok(r):assert seen.setdefault(r['fingerprint'],r['decision'])==r['decision']
            assert k not in arms[r['arm']]
            arms[r['arm']][k]=r
        if name=='public':
            valid=[r for r in g if num(r,'valid')]
            assert [(r['name'],r['status']) for r in g if r['valid']=='0']==[('warehouse_s10009_w0','supplier_timeout')]
            d=Counter(r['effective'] for r in valid)
            pairs=Counter((num(r,'baseline_cert'),num(r,'direct')) for r in valid)
            gains=[r for r in valid if r['baseline_cert']=='0' and r['direct']=='1']
            assert all(num(r,'U')<num(r,'baseline_U') for r in gains)
            feasible=[r for r in valid if r['effective']==FEAS]
            assert {r['name'] for r in feasible if best[r['name']]>=num(r,'U')}==unknown
            v=dict(valid=len(valid),total=len(g),valid_on_time=len(valid)-count(valid,'overrun'),failures=len(g)-len(valid),overruns=count(g,'overrun'),root=d['root'],route=d[CERT],direct=count(g,'direct'),on_time_direct=sum(num(r,'direct') for r in valid if not num(r,'overrun')),feasible=d[FEAS],undecided=sum(k.startswith('undecided') for k in [r['effective'] for r in valid]),ab_direct=count(g,'baseline_cert'),better=sum(num(r,'U')<num(r,'baseline_U') for r in valid),tie=sum(r['U']==r['baseline_U'] for r in valid),worse=sum(num(r,'U')>num(r,'baseline_U') for r in valid),supply_total_s=sec(g,'return_ms'),care_total_s=sec(g,'care_ms'))
            match(name,t,'pipeline',**v)
            v.update(added=len(gains),abonly=pairs[1,0],both=pairs[1,1],neither=pairs[0,0],short=len(feasible)-len(unknown))
            metrics.append(v)
            continue
        for arm,records in arms.items():
            rows=list(records.values())
            f=Counter(r['decision'] for r in rows)
            q=dict(total=len(rows),resolved=sum(map(ok,rows)),root=f['root'],route=f[CERT],direct=f['root']+f[CERT],feasible=f[FEAS],timeout=sum('timeout' in r['decision'] for r in rows),nodes_limited=f['undecided_node_cap'],subset_limited=f['undecided_hk_limit'])
            if name=='nodes':
                q.update(resolved_without_21_possible=sum(ok(records[k]) for k in safe))
            else:
                q.update(fill_total=count(rows,'fill'),plans=sum(num(r,'U')>=0 for r in rows),supply_total_s=sec(rows,'supply_ms'))
            match(name,t,arm,**q)
        if name=='nodes':node[t]=arms
        else:fleet[t]=arms
assert nrows==90200
print('90,200 rows and 12,000 trace records verified against the archived schedules.')
def group(t,a):return list(fleet[t][a].values())
def delta(t,b,c,key='resolved'):return num(ref['nodes'][t,b],key)-num(ref['nodes'][t,c],key)
def contrast(b,c,k='resolved'):return [delta(t,b,c,k) for t in range(1,26)]
for t in range(1,26):
    for k in fleet[t]['fixed']:
        trip=[fleet[t][a][k] for a in ['fixed','shuffle','scaled']]
        hs=[indices(I/(r['name']+'.txt')) for r in trip]
        assert hs[0][1]==hs[1][1]==hs[2][1]
        n=500-num(trip[0],'fill')
        assert hs[0][2][:n]==hs[1][2][:n] and trip[0]['fill']==trip[1]['fill']
        assert [r['centers'] for r in trip]==['6','6','75']
        assert trip[2]['fill']=='0'
p=metrics[0]; b=node[1]['BX'];cend=node[1]['CX']
alone=[k for k in b if ok(b[k]) and not ok(cend[k])]
joint=[k for k in b if ok(b[k]) and ok(cend[k])]
bb=[b[k] for k in alone];cc=[cend[k] for k in alone]
capped=[k for k,j in node[1]['C5'].items() if j['decision']=='undecided_node_cap']
assert all(b[k]['decision']==cend[k]['decision'] for k in joint)
scaled=group(1,'scaled'); called=[x for x in scaled if x['raw']!='root']
assert all(x['decision']==x['raw'] for t in fleet for x in group(t,'scaled'))
pools=read(data/'pools.csv')
fl=[x for x in pools if x['study']=='fleet' and x['W']=='500']
assert len(fl)==40
abc=read(A/'measurements.csv')
def strata(arm,quarter):
    rows=[x for x in read(rev/'phase3_practical_ablation_782.csv') if x['variant']=='full']
    levels=sorted(float(r['dom_mean']) for r in rows)
    assert len(levels)==782
    cuts=[levels[len(levels)*i//4] for i in (1,2,3)]
    d={(r['map'],r['N'],r['W'],r['seed']):sum(float(r['dom_mean'])>q for q in cuts)+1 for r in rows}
    return median([sum(ok(r) for r in abc if r['trial']==str(t) and r['arm']==arm and d[r['map'],r['N'],r['W'],r['seed']]==quarter) for t in range(1,4)])
x=read(R/'decisions/data/budget.csv')
def early(a):return median([sum(r['effective_outcome']==CERT for r in x if r['cohort']=='h' and r['ms']=='50' and r['arm']==a and r['trial']==str(t)) for t in range(1,4)])
def hard(file,kind):
    return sum(r['effective_outcome']==kind for r in read(rev/('phase1_hard172_'+file+'.csv')))
def esc(v):return f'{v:,}'.replace(',','{,}')
v=dict(Valid=p['valid'],Direct=p['direct'],Rate=f"{100*p['direct']/360:.1f}\\%",PubRoot=p['root'],PubRoute=p['route'],Feasible=p['feasible'],Added=p['added'],Better=p['better'],Tie=p['tie'],Worse=p['worse'],Both=p['both'],Only=p['abonly'],Neither=p['neither'],Short=p['short'],Supply=f"{p['supply_total_s']:.3f}",Care=f"{p['care_total_s']:.3f}",PublicRange=span([z['direct'] for z in metrics]),OldFill=esc(count(fl,'component_fill')),Fill=esc(count(group(1,'fixed'),'fill')),MedAll=round(med(scaled,'ms')),MedCalls=round(med(called,'ms')),Peak=round(max(float(x['ms']) for x in scaled)),PeakAll=round(max(float(x['ms']) for t in fleet for x in group(t,'scaled'))),Capped=delta(1,'B5','C5'),Net=delta(1,'BX','CX'),NetRange=span(contrast('BX','CX')),NetCert=delta(1,'BX','CX','direct'),NetSmall=delta(1,'BX','CX','resolved_without_21_possible'),EarlyOnly=len(bb),LateOnly=sum(ok(cend[k]) and not ok(b[k]) for k in b),Joint=len(joint),NeitherNode=sum(not ok(cend[k]) and not ok(b[k]) for k in b),BNodes=int(med(bb,'nodes')),CNodes=esc(int(med(cc,'nodes'))),BMs=f"{med(bb,'ms'):.2f}",LateTimeout=sum('timeout' in r['decision'] for r in cc),LateSubset=sum('hk_limit' in r['decision'] for r in cc),JointEarly=int(median(int(b[k]['nodes']) for k in joint)),JointLate=int(median(int(cend[k]['nodes']) for k in joint)),AtCap=len(capped),Recovered=sum(ok(cend[k]) for k in capped),EarlyCare=early('care'),EarlyCp=early('cp'),HardCare=hard('care_1s',CERT),HardCp=hard('cpsat_pruned_1s',CERT),HardLimit=hard('care_30s','undecided_hk_limit'),HardTime=hard('care_30s','undecided_timeout_postcheck'),NarrowLate=strata('C',1),NarrowEarly=strata('B',1),WideLate=strata('C',4),WideEarly=strata('B',4))
for a,key in [('fixed','Fixed'),('shuffle','Shuffled'),('scaled','Scaled')]:
    q=ref['fleet'][1,a]
    for k in ['direct','root','route','timeout','resolved']:v[key+k.capitalize()]=q[k]
for a in ['BX','CX','B5','C5']:v['Branch'+{'BX':'Free','CX':'Deferred','B5':'Cap','C5':'Leaf'}[a]]=ref['nodes'][1,a]['resolved']
assert v['EarlyCp']==169 and v['EarlyCare']==246
emit('placement_numbers.tex',''.join('\\newcommand{\\Trial'+k+'}{'+str(z)+'}\n' for k,z in v.items()))
def line(*cells):return ' & '.join(map(str,cells))+r' \\'+'\n'
for name,labels,heads in [('fleet',[('fixed','6, component order'),('shuffle','6, random fill'),('scaled','75, no fill')],['Centers and fill','Median $U$','Root','Route','Feas.','Time','Resolved','Range']),('nodes',[('C5','Complete, capped'),('B5','Branch, capped'),('CX','Complete, uncapped'),('BX','Branch, uncapped')],['Check and node limit','Cert.','Feas.','Time','Nodes','Size','Resolved','Range'])]:
    s='\\begin{tabular}{@{}lrrrrrrr@{}}\n\\toprule\n'+line(*heads)+'\\midrule\n'
    for a,label in labels:
        q=ref[name][1,a]
        d=[num(ref[name][t,a],'resolved') for t in range(1,26)]
        cols=[int(med(group(1,a),'U')),q['root'],q['route'],q['feasible'],q['timeout']] if name=='fleet' else [q[x] for x in ('direct','feasible','timeout','nodes_limited','subset_limited')]
        s+=line(label,*cols,q['resolved'],span(d))
    emit('controlled_'+name+'.tex',s+'\\bottomrule\n\\end{tabular}\n')
fid=lambda r:tuple(r[k] for k in ('map','N','M','seed'))
costs={(fid(v),v['method']):int(v['cost']) for v in read(R/'results/movingai_coverage/fleet_sweep.csv') if v['method'] in ('route','tour')}
old=read(R/'results/movingai_coverage/cbs_fleet.csv')
diffs=[num(x,'makespan')-min(costs[fid(x),a] for a in ('route','tour')) for x in old if x['solved']=='1']
assert len(old)==1200 and [sum(d<0 for d in diffs),diffs.count(0),sum(d>0 for d in diffs)]==[2,960,237]
print('Tables S8, S26, S27 and supporting numbers verified.')

