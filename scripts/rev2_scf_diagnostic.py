import argparse
import concurrent.futures
import csv
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import resource
import signal
import subprocess
import sys
import tempfile
import time

import highspy
import numpy as np
from rev2_scf_milp_benchmark import parse_rmat, write_single_rmat

ROOT=Path(__file__).resolve().parents[1]
REV=ROOT/'results/revision'
W=ROOT/'scripts/rev2_scf_hard140_benchmark.py'
ORIGINAL=REV/'scf_diagnostic'
SENTINEL='room_N20_W60_s20001'
MATRIX=REV/'phase1_hard_subset.rmat'
PLAN=ORIGINAL/'schedule.csv'

def load_order():
    with (REV/'phase4_hard140_scf_30s.csv').open() as f:
        names=[r['name'] for r in csv.DictReader(f) if int(r['crashes'])>0]
    assert len(set(names))==len(names)==13 and SENTINEL not in names
    for lane,name in enumerate([SENTINEL]+names):
        for i in range(1,51 if lane==0 else 11):
            for pos,cap in enumerate([4096,0] if (i+lane)%2 else [0,4096],1):
                yield dict(id=f'{lane:02d}-{i:02d}-{pos}',name=name,group='prior' if lane==0 else 'retry13',
                           pair=i,position=pos,cap_mib=cap,cpu=lane*2)

def write_csv(path,rows):
    tmp=path.with_suffix('.tmp')
    with tmp.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)

def make_inputs(folder):
    names={r['name'] for r in load_order()}
    for item in parse_rmat(MATRIX):
        if item[0] in names:
            write_single_rmat(folder/(item[0]+'.rmat'), *item)
    assert len(list(folder.glob('*.rmat')))==14

def command(row, folder):
    return [sys.executable,str(W),'--single-rmat',str(folder/(row['name']+'.rmat')),
            '--budget-ms','30000.0','--mem-limit-mb',str(row['cap_mib']),'--cpu',str(row['cpu'])]

def run_one(row,folder):
    started=datetime.now(timezone.utc).isoformat()
    t0=time.monotonic()
    peak=hwm=0
    timed_out=False
    seen_affinity=False
    seen_limit=False
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        p=subprocess.Popen(command(row,folder),stdout=out,stderr=err)
        status=Path(f'/proc/{p.pid}/status')
        while p.poll() is None:
            try:
                s=status.read_text()
                vals=dict(re.findall(r'^(VmPeak|VmHWM):\s+(\d+)',s,re.M))
                peak=max(peak,int(vals.get('VmPeak',0)))
                hwm=max(hwm,int(vals.get('VmHWM',0)))
                if os.sched_getaffinity(p.pid)=={row['cpu']}:
                    seen_affinity=True
                    expected=row['cap_mib']*1024**2 if row['cap_mib'] else resource.RLIM_INFINITY
                    seen_limit |= resource.prlimit(p.pid,resource.RLIMIT_AS)[0]==expected
            except (ProcessLookupError, FileNotFoundError, PermissionError):
                pass
            if time.monotonic()-t0>60:
                timed_out=True
                p.kill()
                p.wait()
                break
            time.sleep(.05)
        elapsed=round((time.monotonic()-t0)*1000,3)
        out.seek(0)
        err.seek(0)
        stdout=out.read().decode(errors='replace').strip()
        stderr=err.read().decode(errors='replace').strip()
    rc=p.returncode
    obj={}
    if rc==0:
        obj=json.loads(stdout)
    label='watchdog' if timed_out else ('signal' if rc<0 else ('worker_error' if rc else obj['effective_outcome']))
    return dict(**row,started_utc=started,rc=rc,signal=signal.Signals(-rc).name if rc<0 else '',
                observed_affinity=int(seen_affinity),observed_limit=int(seen_limit),status=label,
                host_elapsed_ms=elapsed,worker_ms=obj.get('total_ms',''),worker_rss_mb=obj.get('rss_mb',''),
                sampled_vmhwm_kib=hwm or '',sampled_vmpeak_kib=peak or '',
                stderr=' | '.join(stderr.replace(str(ROOT),'.').splitlines())[:1200])

def main():
    ap=argparse.ArgumentParser(description='Run the preregistered paired SCF diagnostic separately from the benchmark.')
    ap.add_argument('--prepare',action='store_true')
    ap.add_argument('--out',type=Path,help='A new directory for independent raw records')
    ap.add_argument('--cpus',help='Optional comma-separated list of available CPUs for replay')
    a=ap.parse_args()
    plan=list(load_order())
    if a.prepare:
        if PLAN.exists(): raise SystemExit('Schedule already exists')
        write_csv(PLAN,plan)
        return
    if not a.out: ap.error('specify a fresh --out directory')
    with PLAN.open() as f:
        assert list(csv.DictReader(f))==[{k:str(v) for k,v in r.items()} for r in plan]
    for line in (ORIGINAL/'inputs.sha256').read_text().splitlines():
        digest,rel=line.split('  ',1)
        if hashlib.sha256((ROOT/rel).read_bytes()).hexdigest()!=digest:
            raise RuntimeError('Protocol input mismatch '+rel)
    if resource.getrlimit(resource.RLIMIT_AS)[0]!=resource.RLIM_INFINITY:
        raise RuntimeError('Uncapped arm needs unlimited inherited address space')
    if a.cpus:
        cpus=[int(x) for x in a.cpus.split(',')]
        for r in plan: r['cpu']=cpus[(r['cpu']//2)%len(cpus)]
    assert {r['cpu'] for r in plan}<=os.sched_getaffinity(0)
    a.out.mkdir(parents=True,exist_ok=False)
    print('Python',sys.version.split()[0],'HiGHS',highspy.Highs().version(),'NumPy',np.__version__,flush=True)
    lanes={}
    for r in plan:lanes.setdefault(r['cpu'],[]).append(r)
    with tempfile.TemporaryDirectory() as td:
        folder=Path(td)
        make_inputs(folder)
        import threading
        lock=threading.Lock()
        completed=[]
        def lane(seq):
            for row in seq:
                result=run_one(row,folder)
                with lock:
                    completed.append(result)
                    write_csv(a.out/'attempts.csv',sorted(completed,key=lambda x:x['id']))
                    if len(completed)%10==0 or result['rc']:
                        print(len(completed),result['id'],result['status'],result['signal'],
                              'abnormal',sum(r['rc']!=0 for r in completed),flush=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=len(lanes)) as pool:
            list(pool.map(lane,lanes.values()))
    assert len(completed)==360
    assert not any(r['rc']>0 for r in completed)

if __name__=='__main__':main()
