import argparse, csv, io
from statistics import median
from collections import Counter, defaultdict
from common import A,D,LABEL
from common import SIZES,check,read_a,baselines,csvrows,code,checkpilot
from pathlib import Path
def paired():
    short=read_a(D/'budget.csv')
    _,ids,one=baselines()
    check(len(short)==12216 and len(one)==1018,'coverage')
    sub=defaultdict(dict)
    for r in short+one:
        key=(r['cohort'],int(r['ms']),int(r['trial']),r['arm'])
        obj=sub[key]
        check(r['name'] not in obj,'duplicate measure')
        obj[r['name']]=code(r['effective_outcome'])
    records=[];medians={}
    logged=csvrows(D/'curves.csv')
    check(len(logged)==len(sub)==52,'subgroups')
    for q in logged:
        k='d' if q['cohort']=='Hard' else 'h'
        s='care' if q['solver']=='CARE' else 'cp'
        v=sub[k,int(q['ms']),int(q['trial']),s]
        check(set(v)==ids[k].keys(),'case identity')
        for m in ('c','f','u'):check(int(q[m])==Counter(v.values())[m],'original curves')
    for k in ('h','d'):
        for ms in (50,100,250,500,1000):
            trials=[]
            for t in ([0] if ms==1000 else [1,2,3]):
                row=dict(cohort=LABEL[k],ms=ms,trial=t,n=SIZES[k])
                sets=[]
                for a in ('care','cp'):
                    g=sub[k,ms,t,a]
                    check(g.keys()==ids[k].keys(),'inventory')
                    z=Counter(g.values())
                    sets.append({i for i,v in g.items() if v in ('c','f')})
                    row.update({a:len(sets[-1]),a+'_cert':z['c'],a+'_feasible':z['f'],a+'_open':z['u']})
                x,y=sets
                row.update(both=len(x&y),only_care=len(x-y),only_cp=len(y-x),neither=SIZES[k]-len(x|y))
                trials.append(row);records.append(row)
            for arm in ['care','cp','only_cp','only_care','both']:
                v=[r[arm] for r in trials]
                medians[k,ms,arm]=(min(v),int(median(v)),max(v))
    return records,medians
def pilot():
    ps=csvrows(D/'pilot.csv')
    checkpilot(ps,D/'pilot_plans')
    check(len(ps)==20 and all(int(r['valid']) and not int(r['overrun']) and float(r['care_ms'])<=1000 and
          r['status']=='valid' for r in ps),'pilot generation')
    roots=sum(r['effective']=='root' for r in ps)
    direct=sum(int(r['direct']) for r in ps)
    check((roots,direct)==(2,15),'pilot counts')
    from paired import match
    counts,detail=match(ps)
    return len(ps),roots,direct,counts,detail
def outputs():
    records,med=paired()
    values={}
    for key,slot in [('h','Hold'),('d','Hard')]:
        for arm,solver in [('care','Care'),('cp','Cp')]:
            for b,tag in [(50,'Low'),(250,'Quarter'),(500,'Half')]:
                values[slot+solver+tag]=med[key,b,arm][1]
    for b,val in [(250,0),(500,1)]:
        check(med['d',b,'only_cp']==(val,val,val),'paired exclusivity')
    check(med['d',250,'care']==(105,105,105) and med['d',250,'cp']==(41,41,41),'quarter-second repeats')
    check(max(hi-lo for (k,b,a),(lo,_,hi) in med.items() if a in ('care','cp'))==1,'decision spread')
    n,root,direct,stats,detail=pilot()
    saved,now,shorter,equal,longer=stats
    check(direct==now,'direct counts')
    values.update(PilotBaseline=saved,PilotShorter=shorter,PilotEqual=equal,PilotLonger=longer)
    values.update(PilotSize=n,PilotRoot=root,PilotRoute=direct-root,PilotDirect=direct)
    buf=io.StringIO()
    w=csv.DictWriter(buf,fieldnames=records[0],lineterminator='\n')
    w.writeheader();w.writerows(records)
    table=''.join('\\newcommand{\\Budget'+k+'}{'+str(v)+'}\n' for k,v in values.items())
    return {'budget_numbers.tex':table,'paired.csv':buf.getvalue(),'pilot_comparison.csv':detail}
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--write',type=Path)
    opt=p.parse_args()
    for name,payload in outputs().items():
        if opt.write:
            opt.write.mkdir(exist_ok=True,parents=True)
            (opt.write/name).write_text(payload)
        else:check((A/'generated'/name).read_text()==payload,'output differs',name)
    print('12,216 fresh measurements, 1,018 anchor records, 26 paired comparisons and 20 pilot paths verified')
