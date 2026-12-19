from pathlib import Path
from statistics import median as med, mean
from collections import Counter, defaultdict
from functools import lru_cache
import csv, gzip, random, json, argparse, math

D=Path(__file__).resolve().parent
R=D/'records'
P=D/'original'
parser=argparse.ArgumentParser()
parser.add_argument('--write', type=Path)
args=parser.parse_args()
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def render(file,s):
    b=(s.strip()+'\n').encode()
    if args.write:
        args.write.mkdir(exist_ok=True,parents=True)
        (args.write/file).write_bytes(b)
    else:
        assert (D/'generated'/file).read_bytes()==b,file
index={int(x['id']):x for x in rows(R/'index.csv')}
assert len(index)==105 and sum(int(x['total_runs'])*int(x['inputs']) for x in index.values())==661800
@lru_cache(maxsize=10)
def data(i):
    out=defaultdict(dict)
    with gzip.open(R/f'{i:03d}.csv.gz','rt',encoding='utf-8',newline='') as f:
        for x in csv.DictReader(f):
            j=int(x['repeat'])
            assert (x['batch']=='original')==(j<=int(index[i]['original_runs']))
            k=x['case_key']
            assert k not in out[j]
            out[j][k]=x
    assert sorted(out)==list(range(1,int(index[i]['total_runs'])+1))
    assert len(out[1])==int(index[i]['inputs']) and all(g.keys()==out[1].keys() for g in out.values())
    return out
def outcome(x):
    return next(x[k] for k in ('decision','eff_outcome','effective_outcome','effective','outcome','care_eff','judge_outcome','care_outcome') if k in x)
cert='certified_by_route_relaxation'
feas='relaxation_feasible'
def ok(x):return outcome(x) in (cert,feas)
rounds=range(1,26)
def values(a,c):return [float(z[c]) for z in a]
def count(a,c):return sum(int(z[c]) for z in a)
def span(a):
    a=list(a)
    return str(min(a)) if min(a)==max(a) else f'{min(a)}--{max(a)}'
def num(a):
    if int(a)==a:return str(int(a))
    return str(a)
def body(tab,head,lines):
    return '\n'.join([r'\begin{tabular}{@{}'+tab+r'@{}}',r'\toprule',head+r' \\',r'\midrule',*[' & '.join(map(str,x))+r' \\' for x in lines],r'\bottomrule',r'\end{tabular}'])
mac={}
def add(k,v):mac[k]=v
for i,test,n in [(11,lambda z:outcome(z)==cert,249),(28,lambda z:z['direct_cert']=='1',272),(93,lambda z:z['loop_terminal'] in ('root_certified','optimal'),343),(38,lambda z:outcome(z)==cert,553)]:
    sets=[{k for k,z in q.items() if test(z)} for q in data(i).values()]
    assert len(sets[0])==n and all(x==sets[0] for x in sets)
for i in (93,94,95,96,97,98,99):
    assert all(z['loop_terminal']==data(93)[1][k]['loop_terminal'] for q in data(i).values() for k,z in q.items())


tbl=[]
for first,title,nn in [(57,'Holdout',337),(60,'New seeds',664)]:
    name='holdout' if first==57 else 'fresh'
    raw=rows(P/(name+'.csv'))
    assert len(raw)==9*nn
    for x in raw:
        z=data(first+['blind','gate1000','gate250'].index(x['arm']))[1+int(x['trial'])]['/'.join(x[k] for k in ('map','seed','win'))]
        assert x.items()<=z.items()
    trial_times=[]
    for i,a in enumerate(['Blind',r'CARE 1\,s',r'CARE 250\,ms']):
        d=data(first+i)
        times=[sum(values(d[r].values(),'total_ms'))/1000 for r in rounds]
        trial_times.append(med(times[:3]))
        t=list(d[1].values())
        for r in rounds:
            a0=data(first)[r]
            assert set(a0)==set(d[r]) and len(a0)==nn
            worse={k for k,z in d[r].items() if int(z['final_U'])>int(a0[k]['final_U'])}
            assert worse==({'room/10006/1'} if first==57 and i==1 else set())
            assert all(z['U']==a0[k]['U'] and int(z['final_U'])>=int(a0[k]['final_U']) for k,z in d[r].items())
            if i:
                assert all(z['cert']==data(first+1)[r][k]['cert'] for k,z in d[r].items())
                assert count(d[r].values(),'cert')==(249 if first==57 else 489)
                assert count(d[r].values(),'overrun')==((1 if first==57 else 2) if i==1 else 0)
                assert sum(outcome(x).startswith('undecided') for x in d[r].values())==(1 if first==57 else 2*i)
        if i==2:
            add('Cap'+('Old' if first==57 else 'New'),f"{max(float(z['care_ms']) for r in [1,2,3] for z in d[r].values()):.2f}")
        tbl.append([title if i==0 else '',a,*[f'{v:.3f}' for v in times[:3]],f'{med(times[:3]):.3f}',count(t,'cert') if i else '--',sum(outcome(z).startswith('undecided') for z in t) if i else '--',count(t,'overrun'),len(worse)])
    if first==60:
        for n,v in zip(['Blind','Full','Short'],trial_times):add('Fresh'+n,f'{v:.2f}')
        add('FreshCount',nn)
        add('FreshCert',count(d[1].values(),'cert'))
        assert sum(float(z['care_ms'])>250 for z in data(61)[1].values())==4
render('policy_trials.tex',body('llrrrrrrrr',r'Sample & Policy & Run 1 & Run 2 & Run 3 & Median & Cert. & Undec. & Late & Worse',tbl))
assert json.loads((P/'population.json').read_text())['root']==56

cross=rows(P/'cross.csv')
assert len(cross)==480
distribution=['clustered','uniform']
delta={}
lines=[]
for i in range(63,67):
    a=list(data(i)[1].values())
    assert len(a)==120 and all(z['valid']=='1' for z in a)
    dist=distribution[(i-63)//2]
    root=count(a,'root')
    direct=count(a,'direct')
    post=count(a,'final_opt')
    assert all(count(x.values(),'direct')==direct for x in data(i).values())
    extra=mean(values(a,'reseed_ms'))
    lines.append([dist.title() if i%2 else '', 'Seed A+B' if i%2 else '+ reseeding',root,f'{direct-root}/{120-root}',f'{direct} ({100*direct/120:.1f}\\%)',f'{post} ({100*post/120:.1f}\\%)',f'{extra:.1f}'])
    print(dist,i,root,direct,post,'mean construction and extra ms',mean(values(a,'ab_ms')),extra)
    for k,z in data(i)[1].items():
        assert z['dist']==dist
        if i%2==0:
            base=data(i-1)[1][k]
            assert z['fp']==base['fp'] and int(z['U_sup'])<=int(base['U_sup'])
            delta[dist,z['map'],int(z['seed']),int(z['win'])]=int(z['direct'])-int(base['direct'])
    assert not any(outcome(z).startswith('undecided') for z in a)
    assert all(x.items()<=data(i)[1]['/'.join(x[k] for k in ('map','seed','win'))].items() for x in cross if x['arm']==a[0]['arm'] and x['dist']==dist)
assert min(delta.values())==0
render('supplier_distribution.tex',body('llrrrrr',r'Targets & Supplier & Root & Route & Direct & After loop & Extra ms',lines))
maps=['warehouse','room','random','den520d']
clusters=[[[sum(delta[d,m,s,w] for w in range(3)) for d in distribution] for s in range(50000,50010)] for m in maps]
def effects(draw):
    a,b=map(sum,zip(*draw))
    return [100*v/120 for v in (a,b,b-a)]
rng=random.Random(20261214)
draws=[effects([rng.choice(g) for g in clusters for _ in range(10)]) for _ in range(10000)]
for k,v,s in zip(['Clust','Unif','Delta'],effects(sum(clusters,[])),zip(*draws)):
    add('Gain'+k,f'{v:.2f} [{sorted(s)[249]:.2f}, {sorted(s)[9749]:.2f}]')
for i,ids,field,k,expected in [(26,range(25,30),'direct_cert','Lacam',284),(28,range(25,30),'direct_cert','Seed',83),(63,(63,64),'direct','Cluster',22),(65,(65,66),'direct','Uniform',55)]:
    groups=[data(j) for j in ids]
    for r in rounds:
        b=[(name,x) for name,x in data(i)[r].items() if x[field]=='0']
        val=sum(min(int(g[r][key]['final_U']) for g in groups)<int(z['U_sup']) for key,z in b)
        assert val==expected
    add('Short'+k,f'{val}/{len(b)}')


safe={x['fingerprint'] for x in rows(P/'input_screen.csv') if x['pair_compatible_21']=='0'}
assert len(safe)==687
abc=[data(i) for i in (103,104,105)]
for z in rows(P/'measurements.csv'):
    k='/'.join(z[j] for j in ('map','N','W','seed','fingerprint'))
    assert z.items()<=abc['ABC'.index(z['arm'])][int(z['trial'])][k].items()
cat=[]
summary=[]
for q,title in zip(abc,['CARE (candidate and branch)','Branch only','Complete assignment']):
    totals=[]
    for r in rounds:
        x=list(q[r].values())
        assert len(x)==782
        t=values(x,'ms')
        totals.append([sum(ok(z) for z in x),sum(outcome(z)==cert for z in x),sum(outcome(z)==feas for z in x),*[sum(tag in outcome(z) for z in x) for tag in ('timeout','node_cap','hk_limit')],med(t),sorted(t)[math.ceil(.95*len(t))-1]])
        assert sum(totals[-1][1:6])==782
    st=[med(s) for s in zip(*totals[:3])]
    cat.append([title,*st[:6],f'{st[6]:.3f}',f'{st[7]:.2f}'])
    summary.append([title,st[0],span(z[0] for z in totals[3:])])
render('route_checks.tex',body('lrrrrrrrr','Check timing & Resolved & Cert. & Feas. & Time & Nodes & Size & p50 & p95',cat))
gaps=[]
for r in rounds:
    a,b,c=(d[r] for d in abc)
    assert a.keys()==b.keys()==c.keys()
    for k in a:
        assert len({outcome(z) for z in [a[k],b[k],c[k]] if ok(z)})<=1
    k0=[k for k in c if 'node_cap' in outcome(c[k])]
    hit=[k for k in k0 if ok(b[k])]
    only=[k for k in a if ok(a[k]) and not ok(b[k])]
    if r<=3:
        assert (len(k0),len(hit),med(int(b[k]['nodes']) for k in hit))==(378,365,22)
        assert len(only)==10 and sum('timeout' in outcome(b[k]) for k in only)==7 and sum('node_cap' in outcome(b[k]) for k in only)==3
        for k,z in a.items():
            if ok(z):
                x=data(38)[1][k.rsplit('/',1)[0]]
                assert (x['nodes'],x['hk_calls'],outcome(x))==(z['nodes'],z['calls'],outcome(z))
    assert sum(int(ok(b[k]))-int(ok(c[k])) for k,z in a.items() if z['fingerprint'] in safe)==343
    gaps.append(sum(ok(z) for z in b.values())-sum(ok(z) for z in c.values()))
assert gaps[:3]==[403,404,403] and (min(gaps),max(gaps))==(401,404)
add('BranchGain',med(gaps[:3]))
add('BranchCount',cat[1][1])
add('LeafCount',cat[2][1])
add('FullCount',cat[0][1])


study=[]
joint=Counter()
for sample,ms,ids in [('Holdout',50,[67,68]),('Hard',250,[79,80]),('Holdout',1000,[11,13,17]),('Hard',1000,[19,21,(23,49)]),('Holdout',30000,[12,14,18]),('Hard',30000,[20,22,(24,50)])]:
    vals=[[] for _ in ids]
    for r in rounds:
        for j,i in enumerate(ids):
            d=data(i)[r] if type(i)==int else {**data(i[0])[r],**data(i[1])[r]}
            assert len(d)==(337 if sample=='Holdout' else 172)
            vals[j].append(sum(ok(z) for z in d.values()))
            if j==0:care=d
            else:
                assert care.keys()==d.keys()
                for k,x in d.items():
                    if ok(x) and ok(care[k]):
                        assert outcome(x)==outcome(care[k])
                        joint[j]+=1
    n=3 if ms<1000 else 1
    study.append([sample+' '+(str(ms)+' ms' if ms<1000 else str(ms//1000)+' s'),' / '.join(str(med(a[:n])) for a in vals),str(25-n)+' '+('concurrent' if ms==30000 else 'isolated'),' / '.join(span(a[n:]) for a in vals)])
assert joint[2]==17381
add('ScfPairs',f'{joint[2]:,}'.replace(',','{,}'))
study.append(['Route checks',' / '.join(str(s[1]) for s in summary),'22 isolated',' / '.join(s[2] for s in summary)])
for ref,other,name,n in [(33,36,'Reseeding',3),(34,37,'LaCAM*',1)]:
    a=[];b=[]
    for r in rounds:
        x,y=data(ref)[r],data(other)[r]
        assert all(x[k]['final_U']==y[k]['final_U'] for k in x)
        a.append(sum(values(x.values(),'total_ms')))
        b.append(sum(values(y.values(),'total_ms')))
    rr=[100*(1-t/s) for s,t in zip(a[n:],b[n:])]
    study.append([name+' saving',f'{100*(1-med(b[:n])/med(a[:n])):.1f}\\%',str(25-n)+' isolated',f'{min(rr):.1f}--{max(rr):.1f}\\%'])
for r in rounds:
    assert len(data(89)[r])==39
    assert all(z['U60']==data(89)[1][k]['U60'] for k,z in data(89)[r].items())
    assert sum(int(z['u'])<int(data(86)[1][k]['U']) for k,z in data(89)[r].items())==35
    assert sum(ok(z) and outcome(z)==cert for z in data(86)[r].values())==0
    assert not any(int(z['collision_gap_lo'])>0 for z in data(89)[r].values())
    assert sum(int(z['U_reseed'])<int(z['U_orig']) and float(z['reseed_ms'])<=1000 for z in data(52)[r].values())==24
f=[1+count(data(89)[r].values(),'new_proof') for r in rounds]
assert f[0]==4 and Counter(f[1:])=={2:22,3:2}
study.append(['Fleet optima',f'{f[0]}/40','24 concurrent',span(f[1:])+'/40'])
render('repeat_results.tex',body('llll',r'Comparison & Original & Additional runs & Additional range',study))
for k,num in [('One','41001'),('Six','41006')]:
    z=data(89)[1]['random_'+num]
    add('Solve'+k,f"{float(z['solve_ms'])/1000:.1f}")
    add('Wall'+k,f"{float(z['wall_ms'])/1000:.1f}")
add('LongRepeat',f"{max(float(z['reseed_ms']) for r in range(2,26) for z in data(52)[r].values())/1000:.3f}")
assert {int(z['others_at_start']) for z in rows(R/'parallel_flow.csv')}=={2,4,5}
refs=defaultdict(set)
for i in (19,20,21,22):
    for k,z in data(i)[1].items():
        if ok(z):refs[k].add(outcome(z))
normal=compared=0
for i,name in [(53,'Limited'),(55,'Unlimited')]:
    assert all(z['rc']=='0' for r in range(1,11) for z in data(i)[r].values())
    x=[z for r in range(11,26) for z in data(i)[r].values()]
    assert len(x)==195 and all(z['observed_affinity']==z['observed_limit']=='1' for z in x)
    add(name+'Exits',sum(z['rc']!='0' for z in x))
    normal+=sum(z['rc']=='0' for z in x)
    for z in x:
        if z['status'] in (cert,feas):
            assert z['rc']=='0' and refs[z['name']]=={z['status']}
            compared+=1
assert (normal,compared)==(292,127)
add('NormalRuns',normal)
add('DiagMatched',compared)
events=Counter(int(t['group']) for t in rows(R/'retry_events.csv'))
assert events[45]==73 and events[49]>0 and events[17]>0
render('follow_numbers.tex','\n'.join('\\newcommand{\\Study'+k+'}{'+str(v)+'}' for k,v in mac.items()))
print('Follow-up checks passed. SCF / CARE pairs:',joint[2],'Serial diagnostic reference matches:',compared)
