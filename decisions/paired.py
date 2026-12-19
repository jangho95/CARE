import csv, io
from collections import Counter
from common import M, R, ROOT, CERT, FEAS, check, csvrows

def match(ps):
    def index(name):
        values = csvrows(R / name)
        found = {r['name']:r for r in values}
        check(len(values)==len(found)==33,'reference inventory')
        return found
    base = index('phase1_sentinel_care_1s.csv')
    meta = index('phase1_sentinel_meta.csv')
    lines = (ROOT/'results/pilot/sentinel_manifest.txt').read_text().splitlines()
    check(len(lines)==108,'expected 36 development windows')
    trios = [lines[i:i+3] for i in range(0,len(lines),3)]
    check(len(ps)==len({r['fp'] for r in ps})==20,'duplicate window')
    rows=[]
    for r in ps:
        n = r['name']
        window = (M / (n+'.txt')).read_text().splitlines()
        check(trios.count(window)==1,'starts or targets differ',n)
        h = window[0].split()
        check(h[6:9]==[r['baseline_U'],r['L'],r['fp']],'baseline header',n)
        b,u,l = int(h[6]),int(r['U']),int(h[7])
        if b==l:
            check(n not in base and n not in meta,'root outcome',n)
            prior='root'
        else:
            t = base[n]
            check([meta[n][x] for x in ('fp','U','L_root')]==[h[8],h[6],h[7]],'reference instance',n)
            check(int(t['T'])==b-1 and float(t['total_ms'])<=1000,'reference threshold or budget',n)
            prior=t['effective_outcome']
            check(prior in (CERT,FEAS),'reference decision',n)
        bd = int(prior in ('root',CERT))
        pd = int(r['direct'])
        check(not (bd and u<b or pd and b<u),'shorter than a certified plan',n)
        rows.append(dict(name=n,fingerprint=r['fp'],root_bound=l,seed_ab_U=b,pipeline_U=u,
                         seed_ab_outcome=prior,pipeline_outcome=r['effective'],seed_ab_direct=bd,
                         pipeline_direct=pd,pipeline_vs_seed_ab=('shorter' if u<b else 'longer' if u>b else 'equal')))
    counts = Counter(r['pipeline_vs_seed_ab'] for r in rows)
    totals = (sum(r['seed_ab_direct'] for r in rows),sum(r['pipeline_direct'] for r in rows),
              counts['shorter'],counts['equal'],counts['longer'])
    check(totals==(17,15,1,15,4),'paired outcomes',totals)
    out=io.StringIO()
    w=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    print('Development pilot: direct certificates Seed A+B 17/20, pipeline 15/20. Pipeline shorter/equal/longer 1/15/4.')
    return totals,out.getvalue()
