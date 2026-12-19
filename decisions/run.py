import argparse, tempfile, os
from pathlib import Path
from common import A, M, MATS, check, plans, matrixparts, emit, baselines, budget_one
from measure import solve, pilot_query
def main():
    p=argparse.ArgumentParser()
    p.add_argument('study',choices=['budget','pilot','smoke'])
    p.add_argument('output',type=Path)
    a=p.parse_args()
    os.sched_setaffinity(0,{0})
    a.output.mkdir(parents=True,exist_ok=False)
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp=Path(tmpdir)
        rows=[]
        if a.study=='pilot':
            import pilot
            for name in plans()['pilot']:
                src=M/(name+'.txt')
                path=a.output/(name+'.json')
                row=pilot.trial(src,path)
                rows.append(pilot_query(src,row,path,tmp))
        else:
            matrices={k:matrixparts(k) for k in MATS}
            known,ids,_=baselines()
            inp=tmp/'case.rmat'
            order=plans()['design']
            if a.study=='smoke':order=order[:2]
            for q in order:
                inp.write_bytes(matrices[q['cohort']][q['name']][3])
                result=solve(q['arm'],q['ms'],inp,tmp)
                check(result['name']==q['name'],'matrix identity')
                row={**q,**result}
                budget_one(row,q,known,ids)
                rows.append(row)
        emit(a.output/(a.study+'.csv'),rows)
        print(a.study,len(rows),'new measurements')
if __name__=='__main__':main()
