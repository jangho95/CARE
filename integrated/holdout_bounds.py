from pathlib import Path
import argparse,csv,json
ROOT=Path(__file__).resolve().parents[1]
R=ROOT/'results'
if not __debug__: raise SystemExit('Run without -O')

def load(rel,n=360):
    with (R/rel).open() as f:
        data=list(csv.DictReader(f))
    rows={(r['map'],r['seed'],r['win']):r for r in data}
    assert len(data)==len(rows)==n,rel
    return rows

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,default=ROOT/'reproduced')
    out=parser.parse_args().output
    cases=load('holdout/holdout_raw_primary.csv')
    gap=load('analysis/holdout_incumbent_gap.csv')
    reseed=load('revision/phase2_sup_seed_ab_reseed.csv')
    unresolved=load('revision/phase3_holdout6_exact.csv',6)
    assert gap.keys()==reseed.keys()==cases.keys()
    key=('room','10006','1')
    lb={k:int(r['L_route']) for k,r in gap.items() if r['L_route'].isdigit()}
    assert set(cases)-lb.keys()=={key}
    probe=json.loads((R/'revision/phase3_room10006_cpsat_check.json').read_text())
    assert probe['instance']=='room_s10006_w1'
    assert probe['T15']['cpsat_status']=='INFEASIBLE'
    assert probe['T16']['effective_outcome']=='relaxation_feasible'
    lb[key]=16
    primary=set();direct=set();extra=set();better=set();result=[]
    for k,r in cases.items():
        u=int(r['U']); lo=lb[k]; sr=reseed[k]
        assert int(gap[k]['U'])==u==int(sr['U_frozen']) and sr['plan_valid']=='1'
        if r['root_cert']=='1' or r['judge_outcome']=='certified_by_route_relaxation':
            direct.add(k)
            assert u==lo
        if r['loop_terminal'] in ('root_certified','optimal'):
            assert int(r['loop_finalU'])==lo
            primary.add(k)
        if sr['final_opt']=='1':
            assert int(sr['final_U'])==lo
            extra.add(k)
        if k in unresolved:
            assert int(unresolved[k]['L_route'])==lo
            best=int(unresolved[k]['best_U'])
            assert best>lo
        else:
            best=lo
            assert k in primary|extra
        assert lo<=best<=u
        if best<u: better.add(k)
        source='CP-SAT T15 and T16' if k==key else gap[k]['source']
        result.append([*k,u,lo,source,best,int(k in direct),int(k in primary),int(k in extra),int(best<u)])
    hits=primary|extra
    assert direct<=primary and not direct&better
    assert (len(direct),len(primary-direct),len(extra-primary),len(hits))==(272,71,11,354)
    assert cases.keys()-hits==unresolved.keys()
    assert len(better)==83 and len(better-hits)==1
    out.mkdir(exist_ok=True,parents=True)
    with (out/'holdout_bounds.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['map','seed','win','initial_U','L_route','route_source','verified_upper','direct','primary','reseed_study','shorter_plan'])
        w.writerows(result)
    print('Routing bound attained: 272 + 71 + 11 = 354/360. Shorter plan: 83/88. Unknown optima: 6.')
if __name__=='__main__': main()
