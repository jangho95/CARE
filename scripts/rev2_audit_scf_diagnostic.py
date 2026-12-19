import csv
from collections import Counter, defaultdict
from pathlib import Path
import hashlib
import json
import argparse

ROOT=Path(__file__).resolve().parents[1]
REV=ROOT/'results/revision'
D=REV/'scf_diagnostic'
CERT='certified_by_route_relaxation'
FEAS='relaxation_feasible'
TIME='undecided_solve_timeout'
FIELDS=['id','name','group','pair','position','cap_mib','cpu']

def read(p):
    with p.open() as f: return list(csv.DictReader(f))
def hashes(file):
    for line in file.read_text().splitlines():
        digest,rel=line.split('  ',1)
        assert hashlib.sha256((ROOT/rel).read_bytes()).hexdigest()==digest, rel
def stats(rows):
    c=Counter(r['status'] for r in rows)
    return dict(attempts=len(rows),signals=c['signal'],watchdog=c['watchdog'],errors=c['worker_error'],
                cert=c[CERT],feasible=c[FEAS],timeouts=c[TIME]+c['undecided_build_timeout'],
                explicit_memory=c['undecided_mem_limit'],peak_sampled_vm_mib=round(max(int(r['sampled_vmpeak_kib'] or 0) for r in rows)/1024,2),
                peak_worker_rss_mib=round(max(float(r['worker_rss_mb'] or 0) for r in rows),2))
def analyze():
    hashes(D/'inputs.sha256')
    hashes(D/'records.sha256')
    plan=read(D/'schedule.csv')
    run=read(D/'run/attempts.csv')
    assert len(run)==len(plan)==len(set(r['id'] for r in run))==360
    assert [dict((k,r[k]) for k in FIELDS) for r in run]==plan
    refs=defaultdict(set)
    for stem in ['phase1_hard172_care_30s','phase1_hard172_cpsat_pruned_30s','phase4_hard140_scf_30s']:
        for r in read(REV/(stem+'.csv')):
            if r['effective_outcome'] in (CERT,FEAS): refs[r['name']].add(r['effective_outcome'])
    pairs=defaultdict(list)
    seen=Counter()
    for r in run:
        assert r['observed_affinity']==r['observed_limit']=='1'
        assert int(r['sampled_vmpeak_kib'])>=int(r['sampled_vmhwm_kib'])>0
        assert (int(r['rc'])<0)==bool(r['signal'])
        if r['rc']=='0':
            assert r['status'] in (CERT,FEAS,TIME,'undecided_build_timeout','undecided_mem_limit')
            assert float(r['host_elapsed_ms'])>=float(r['worker_ms'])>0 and float(r['worker_rss_mb'])>0
        if r['status'] in (CERT,FEAS):
            if refs[r['name']]:
                assert refs[r['name']]=={r['status']},r
                seen['reference_matches']+=1
            else: seen['no_conclusive_reference']+=1
        pairs[r['name'],r['pair']].append(r)
    assert len(pairs)==180
    for a,b in pairs.values():
        assert a['cpu']==b['cpu'] and {a['cap_mib'],b['cap_mib']}=={'4096','0'}
    names=list(dict.fromkeys(r['name'] for r in run))
    retried={r['name'] for r in read(REV/'phase4_hard140_scf_30s.csv') if int(r['crashes'])}
    assert set(names)==retried|{'room_N20_W60_s20001'} and len(names)==14
    per=[]
    for name in names:
        runs=[r for r in run if r['name']==name]
        n=20 if name in retried else 100
        assert len(runs)==n and len({r['status'] for r in runs}&{CERT,FEAS})<=1
        for cap in ('4096','0'):
            items=[r for r in runs if r['cap_mib']==cap]
            assert Counter(r['position'] for r in items)=={'1':n//4,'2':n//4}
            per.append(dict(name=name,group=items[0]['group'],cap_mib=cap,**stats(items)))
    groups={f'{g}_{cap}':stats([r for r in run if r['cap_mib']==cap and r['group']==g])
            for g in ('retry13','prior') for cap in ('4096','0')}
    summary=dict(groups=groups,compared=dict(seen),pairs=len(pairs),
        difference_in_status=sum(a['status']!=b['status'] for a,b in pairs.values()),
        abnormal_exits=sum(int(r['rc'])!=0 for r in run),conclusive_mismatches=0)
    return per,summary
def verify_debugger():

    observations=read(D/'debugger.csv')
    assert len(observations)==70
    for case,n,prepin,status,outcome in [
            ('room_N20_W60_s20001',50,'0','Infeasible',CERT),
            ('random_N10_W50_s20004',20,'1','Optimal',FEAS)]:
        items=[r for r in observations if r['name']==case]
        assert [int(r['attempt']) for r in items]==list(range(1,n+1))
        assert all(r['cap_mib']=='0' and r['worker_cpu']=='28'
                   and r['pinned_before_import']==prepin and r['exit']=='normal'
                   and not r['signal'] and r['solver_status']==status
                   and r['effective_outcome']==outcome for r in items)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--write',action='store_true')
    per,summary=analyze()
    if ap.parse_args().write:
        with (D/'by_instance.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(per[0]))
            w.writeheader()
            w.writerows(per)
        (D/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    else:
        verify_debugger()
        hashes(D/'outputs.sha256')
        assert read(D/'by_instance.csv')==[{k:str(v) for k,v in r.items()} for r in per]
        assert json.loads((D/'summary.json').read_text())==summary
    print(json.dumps(summary,indent=2))
