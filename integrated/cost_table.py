from pathlib import Path
import argparse,csv
from collections import defaultdict
from statistics import median

p=argparse.ArgumentParser()
p.add_argument('--root',type=Path,default=Path('.'))
p.add_argument('--output',type=Path)
args=p.parse_args()
r=args.root/'results/revision'
b=args.root/'decisions/data/budget.csv'
if not b.is_file():
    b=args.root/'TIST/audit/20261214-extension/data/budget.csv'
def read(path):
    with path.open(newline='') as stream:return list(csv.DictReader(stream))
def add(d,k,item):
    assert k not in d
    d[k]=item
def seconds(d,field,keys=None):
    return sum(float(d[k][field]) for k in sorted(d if keys is None else keys))/1000
base=defaultdict(dict)
for row in read(r/'phase2_gate_reseed.csv'):
    if row['mode']=='matched_downstream':
        add(base[row['arm'],int(row['trial'])],"{map}_s{seed}_w{win}".format(**row),row)
meta={x['name']:x for x in read(r/'phase1_holdout_337_meta.csv')}
names=set(meta)
assert len(names)==337 and len(base)==6
for d in base.values():
    assert d.keys()==names
    assert all(d[k]['U_init']==meta[k]['U'] for k in names)
runs=defaultdict(dict)
for a,code in enumerate(['care','cpsat_pruned','cpsat_pruned_8w']):
    for row in read(r/f'phase1_holdout337_{code}_1s.csv'):
        add(runs[a,1000,0],row['name'],row)
for row in read(b):
    if row['cohort']=='h':
        a={'care':0,'cp':1}[row['arm']]
        add(runs[a,int(row['ms']),int(row['trial'])],row['name'],row)
assert len(runs)==27
out=defaultdict(list)
errors=[]
for (a,ms,t),d in sorted(runs.items()):
    assert d.keys()==names
    assert all(d[k]['T']==meta[k]['T'] and d[k]['M']==meta[k]['W'] and d[k]['N']==meta[k]['N'] for k in names)
    cert={k for k in names if d[k]['effective_outcome']=='certified_by_route_relaxation'}
    check=seconds(d,'total_ms')
    if ms==1000 and a:assert round(seconds(d,'solve_ms'),2)==[None,29.93,18.70][a]
    for j in range(3):
        blind=base['blind',j]
        avoided=seconds(blind,'downstream_ms',cert)
        total=check+seconds(blind,'downstream_ms',names-cert)
        out[a,ms].append((len(cert),check,avoided,total,avoided-check))
        if ms==1000 and a==0:
            g=base['care_gated',j]
            assert cert=={k for k in names if g[k]['downstream_called']=='0'}
            errors.append(total-seconds(g,'total_ms'))
assert [round(f(errors),3) for f in (min,max)]==[0.023,0.034]
assert [round(f(row[-1] for row in out[1,100]),2) for f in (min,max)]==[-0.32,0.44]
assert len(out)==11 and sum(map(len,out.values()))==81
lines=[]
for (a,ms),trials in sorted(out.items()):
    n,c,v,t,s=map(median,zip(*trials))
    assert len(trials)==(3 if ms==1000 else 9) and all(x[0]==n for x in trials)
    first=ms==50 or a==2
    if first and a:lines.append(r'\midrule')
    name=['CARE','CP-SAT (1 worker)','CP-SAT (8 workers)'][a] if first else ''
    lines.append(f'{name} & {ms} & {n} & {c:.2f} & {v:.2f} & {t:.2f} & '+chr(36)+f'{s:+.2f}'+chr(36)+r' \\')
tex=Path(__file__).with_name('costs_template.tex').read_text().replace('@@DATA@@','\n'.join(lines))
if args.output:args.output.write_text(tex)
else:print(tex,end='')
