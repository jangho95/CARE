import validate as v
from validate import D,I,R,schedule,public,fleet,unpack,nodecheck,NODECOLS,check,subprocess
from pathlib import Path
from argparse import ArgumentParser
import tempfile,os,json
p=ArgumentParser()
p.add_argument('output',type=Path)
p.add_argument('--trials',nargs='+',type=int,choices=range(1,26),default=list(range(1,26)))
p.add_argument('--study',choices=['public','fleet','nodes','all'],default='all')
p.add_argument('--smoke',action='store_true')
a=p.parse_args()
assert __debug__ and os.sched_getaffinity(0)=={0}
assert R.resolve()==Path.cwd()
a.output.mkdir(parents=True,exist_ok=False)
for t in a.trials:
    jobs=schedule(t)
    for study,order in jobs.items():
        if a.study not in ('all',study):continue
        dest=a.output/f'{t:02}'/study
        dest.mkdir(parents=True)
        proc=None
        if study=='nodes':
            proc=subprocess.Popen([R/'bin/controlled_nodes','measure'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)
        with (dest/'raw.jsonl').open('x') as fp:
            for i,job in enumerate(order):
                if a.smoke and i>= (4 if proc else 1):
                    if proc:proc.stdin.write(job[0]+' skip\n')
                    continue
                with tempfile.TemporaryDirectory() as tmp:
                    v.WORK=Path(tmp)
                    if study=='public':r=public(job,dest)
                    elif study=='fleet':r=fleet(job,dest)
                    else:
                        proc.stdin.write(' '.join(job)+'\n')
                        r=unpack(proc.stdout.readline(),NODECOLS);nodecheck(r,job)
                    r.update(trial=t,index=i)
                    print(json.dumps(r),file=fp,flush=True)
        if proc:
            proc.stdin.close()
            check(proc.wait()==0,'node process')
        print('Replayed',study,'round',t)
    if a.smoke:break
