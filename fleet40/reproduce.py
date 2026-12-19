from pathlib import Path
import argparse
import csv
from collections import Counter
from decimal import Decimal, ROUND_HALF_UP

A=Path(__file__).resolve().parent
P=A.parent
def rows(f):
    with f.open(newline='') as infile:
        return list(csv.DictReader(infile))
def check(ok, *details):
    if not ok: raise ValueError(details)
def indexed(source, key='name'):
    all_rows=list(source)
    by={x[key]:x for x in all_rows}
    check(len(by)==len(all_rows),'duplicate',key)
    return by
def read_cases():
    originals=indexed((x for x in rows(P/'results/extension/agent_scale_raw.csv') if x['N']==x['W']=='500'),'fingerprint')
    fleet=indexed(x for x in rows(A/'data/fleet.csv') if x['checkpoint']=='60000')
    flow=indexed(rows(A/'data/flow.csv'))
    route=indexed(rows(A/'data/route.csv'))
    refs=indexed(rows(A/'data/gate.csv'))
    check(len(originals)==len(flow)==40 and flow.keys()==route.keys()==fleet.keys(),'case set')
    check(Counter(r['group'] for r in refs.values())=={'D2':96,'star':4,'bridge':12},'reference sets')
    check(all((r['yes'],r['no'],r['passed'])==('sat','unsat','1') for r in refs.values()),'reference status')
    check(len({x['fp'] for x in flow.values()})==40,'fingerprints')
    cases=[]
    for name,x in flow.items():
        orig=originals[x['fp']]
        rt=route[name]; fl=fleet[name]
        check(x['fp']==rt['fp']==fl['fp'] and name==orig['map']+'_'+orig['seed'] and orig['map']==x['map'],'source key',name)
        check(orig['effective_outcome'].startswith(('undecided','relaxation_feasible')),'primary status',name)
        check(orig['U']==fl['U'] and fl['U_new']==rt['U']==x['U60'] and float(fl['best_at_ms'])<=60000,'60s checkpoint',name)
        a,c,u,b,l,h=map(int,[orig['U'],fl['U_new'],x['u'],x['b'],rt['lo'],rt['hi']])
        check(x['rc']=='0' and a>=c>=u>=b>=l and l<=h<=c,'interval',name)
        check([int(x[k]) for k in ['prior','proven','improved','new_proof']]==[l==c,b==u,c>u,l<c and b==u],'outcome',name)
        check(int(x['rel_lo'])==l and int(x['rel_hi'])==h,'relaxed data',name)
        cases.append(dict(name=name,map=x['map'],orig=a,after=c,final=u,reseed=int(c<a),short=int(u<a),flow=int(u<c),
            exact=int(l==h),prior=int(l==c),added=int(l<c and b==u),proven=int(b==u),lb=l,ub=h,b=b,
            peak=(float(x['rss_mib']) if x['rss_mib'] else None),rt=rt['term'],over=int(float(x['wall_ms'])>60000),wall=float(x['wall_ms']),rtime=float(fl['return_ms']),
            term=x['term'],gap=max(0,b-h),gap_hi=u-l))
    return cases

def render(case):
    groups=[(m,[r for r in case if r['map']==m]) for m in ['warehouse','room','random','den520d']]
    check(all(len(g)==10 for _,g in groups),'group sizes')
    def count(k,g=case):return sum(x[k] for x in g)
    def avg(k,g=case):
        return (Decimal(count(k,g))/len(g)).quantize(Decimal('0.001'),rounding=ROUND_HALF_UP)
    s=dict(Cases=len(case),Reseed=count('reseed'),Short=count('short'),Flow=count('flow'),Prior=count('prior'),
           Exact=count('exact'),Added=count('added'),Final=count('proven'),Over=count('over'),
           Both=sum(x['reseed']*x['flow'] for x in case),
           Other=sum(x['proven'] for x in case if x['map']!='den520d'),
           Started=len(case)-count('prior'),Open=sum(1 for x in case if x['b']<x['final']),
           OpenShort=sum(x['short'] and x['b']<x['final'] for x in case),
           OpenSame=sum(not x['short'] and x['b']<x['final'] for x in case),
           Timeouts=sum(x['term']=='solve_timeout' for x in case),
           PeakGiB=f"{max(x['peak'] for x in case if x['peak'] is not None)/1024:.1f}",
           Limit=sum(x['rt']=='undecided_hk_limit' for x in case),
           Time=sum('timeout' in x['rt'] for x in case),
           Remax=f"{max(x['rtime'] for x in case)/1000:.3f}",Max=f"{max(x['wall'] for x in case)/1000:.3f}",
           MeanInitial=avg('orig'),MeanReseed=avg('after'),MeanFinal=avg('final'))
    check(s['Time']+s['Limit']+s['Exact']==len(case),'terminations')
    check(s['OpenShort']+s['OpenSame']==s['Open'],'open count')
    check(s['Open']+s['Final']==len(case) and all(x['short'] or not x['proven'] for x in case),'proven subset')
    check(s['Timeouts']==s['Over'] and all((x['term']=='solve_timeout')==bool(x['over']) for x in case),'observed returns')
    check(s['Other']<15 and count('gap')==0,'scope')
    check(sum(x['proven'] and x['flow'] for x in case)==s['Added']==3,'proof count')
    table=[r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrrrrr@{}}',r'\toprule',
       r' & \multicolumn{3}{c}{Mean makespan} & \multicolumn{3}{c}{Shorter plans} & \multicolumn{2}{c}{Proofs} \\',
       r'\cmidrule(lr){2-4}\cmidrule(lr){5-7}\cmidrule(l){8-9}',
       r'Map & Initial & Reseed & Final & Reseed & Flow & Either & Before flow & With flow \\',r'\midrule']
    for m,group in groups+[('All',case)]:
        if m=='All':table.append(r'\midrule')
        vals=[str(avg(k,group)) for k in ['orig','after','final']]+[str(count(k,group)) for k in ['reseed','flow','short','prior','added']]
        table.append(' & '.join([m]+vals)+r' \\')
    table+=[r'\bottomrule',r'\end{tabular*}']
    macros=[r'\newcommand{\Fleet'+k+'}{'+str(v)+'}' for k,v in s.items()]
    gaps=[r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrrrr@{}}',r'\toprule',
          r'Map & Seed & $U_0$ & $U_{60}$ & $\mathrm{OPT}$ & $L_{\mathrm{route}}$ & $U_0{-}\mathrm{OPT}$ & $\mathrm{OPT}{-}L_{\mathrm{route}}$ \\',r'\midrule']
    def interval(a,b):return str(a) if a==b else f'$[{a},{b}]$'
    for x in case:
        if not x['proven']:continue
        lo=x['lb'];hi=min(x['ub'],x['final'])
        vals=[x['map'],x['name'].split('_')[-1],x['orig'],x['after'],x['final'],interval(lo,hi),
              x['orig']-x['final'],interval(x['final']-hi,x['final']-lo)]
        gaps.append(' & '.join(map(str,vals))+r' \\')
    gaps.extend([r'\bottomrule',r'\end{tabular*}'])
    return {'fleet_gaps.tex':'\n'.join(gaps)+'\n','fleet_numbers.tex':'\n'.join(macros)+'\n','fleet_outcomes.tex':'\n'.join(table)+'\n'}
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--write',type=Path,help='Write regenerated files to this directory. Otherwise verify the distributed copies.')
    arg=p.parse_args()
    for name,text in render(read_cases()).items():
        if arg.write:
            arg.write.mkdir(parents=True,exist_ok=True)
            (arg.write/name).write_text(text)
        else:check((A/'generated'/name).read_text()==text,'generated output',name)
    print('500-by-500 outcomes and table verified')
