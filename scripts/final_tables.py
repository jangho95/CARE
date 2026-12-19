from pathlib import Path
from collections import defaultdict
from statistics import median
from tempfile import TemporaryDirectory
import csv, gzip, hashlib, math, shutil, subprocess, sys

ROOT = Path(__file__).resolve().parents[1]


def public_row():

    with gzip.open(ROOT/'controlled/data/01-public.csv.gz', 'rt') as f:
        rows = list(csv.DictReader(f))
    valid = [r for r in rows if r['valid']=='1']
    unc = [r for r in valid if r['effective']!='root']
    assert (len(rows), len(valid), len(unc)) == (360,359,345)
    cert = sum(r['effective']=='certified_by_route_relaxation' for r in unc)
    direct = sum(int(r['direct']) for r in valid)
    u = [int(r['U']) for r in valid]
    gap = [int(r['U'])-int(r['L_route']) for r in valid]
    ratios = [int(r['U'])/int(r['L_route']) for r in valid]
    cost = [float(r['care_ms']) for r in unc]
    assert direct == gap.count(0) == len(valid)-len(unc)+cert
    def stats(a):
        return f"{median(a):.2f}/{sorted(a)[math.ceil(.95*len(a))-1]:.2f}"
    return ' & '.join(['Routing + LaCAM*', str(median(u)), str(gap.count(0)),
        str(sum(g<=2 for g in gap)), stats(ratios), str(len(valid)-len(unc)),
        f'{cert}/{len(unc)} ({100*cert/len(unc):.1f}'+r'\%)',
        f'{direct} ({100*direct/len(rows):.1f}'+r'\%)','--',stats(cost)])+r' \\'


def fleet_fill(cells):

    with (ROOT/'controlled/data/pools.csv').open() as f:
        data = [r for r in csv.DictReader(f) if r['study']=='fleet']
    def key(r):
        return (r['map'],r['seed'],int(r['N']),int(r['W']))
    by_key = {key(r):int(r['component_fill']) for r in data}
    records = [key(r) for rows in cells.values() for r in rows]
    assert len(data)==len(records)==len(set(records))==600 and set(records)==by_key.keys()
    return {(n,w):sum(by_key[key(r)] for r in rows)*100/(len(rows)*w)
            for (n,w),rows in cells.items()}


def reproduce(generate):
    if not __debug__:
        raise SystemExit('Use Python without -O to retain consistency checks.')
    dest = ROOT/'TIST/paper/2nd_round/generated_rev2'
    refs = ROOT/'integrated/revision_tables.sha256'
    expected = {line.split()[1]:line.split()[0] for line in refs.read_text().splitlines()}
    assert len(expected)==30
    with TemporaryDirectory() as td:
        stage = Path(td)/'generated_rev2'
        generate(stage)
        for job in ['decisions/summarize.py','controlled/reproduce.py',
                    'followup/reproduce.py','fleet40/reproduce.py']:
            subprocess.run([sys.executable,'-B',str(ROOT/job),'--write',str(stage)],cwd=ROOT,check=True)
        table = subprocess.check_output([sys.executable,'-B','integrated/cost_table.py'],cwd=ROOT)
        (stage/'supp_reseeding_costs.tex').write_bytes(table)
        subprocess.run([sys.executable,'-B','integrated/holdout_bounds.py','--output',td],cwd=ROOT,check=True)
        actual = {f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in stage.glob('*.tex')}
        bad = sorted(f for f in actual.keys()|expected.keys() if actual.get(f)!=expected.get(f))
        if bad:
            raise SystemExit('Candidate hash mismatch: '+', '.join(bad))
        dest.mkdir(parents=True,exist_ok=True)
        for name in expected:
            shutil.copyfile(stage/name,dest/name)
        (ROOT/'reproduced').mkdir(exist_ok=True)
        shutil.copyfile(Path(td)/'holdout_bounds.csv',ROOT/'reproduced/holdout_bounds.csv')
    print('All 30 revision TeX files regenerated and checked against the submitted sources:',dest)
