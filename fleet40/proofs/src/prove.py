from pathlib import Path
import argparse,os,subprocess as sp,json,hashlib
def run(*args,**kw):return sp.run(list(map(str,args)),check=True,**kw)
def instrument(src,dest):
    text=src.read_text()
    assert text.count('sat.add(')==8
    body=text[:text.index('struct Result {')].replace('sat.add(', 'emit(')
    body=body.replace('  CaDiCaL::Solver sat;', '''  CaDiCaL::Solver sat;
  vector<int> stream;
  void emit(int x) { stream.push_back(x); sat.add(x); }''')
    dest.write_text(body+r"""
int main(int argc,char **argv) {
  need(argc==6,"arguments");
  ifstream net(argv[1]), hints(argv[2]);
  Instance g(net);
  g.hint.assign(7,Vec(g.N));
  for (auto &v:g.hint) for(int &x:v) need(bool(hints>>x),"hint");
  need(validate(g,g.hint,6)==6,"path cost");
  Deadline d(600000);
  Model m(g,5,d);
  need(m.sat.trace_proof(argv[4]),"proof output");
  m.build();
  ofstream f(argv[3]);
  f<<"p cnf "<<m.vars<<" "<<m.clauses<<"\n";
  long n=0;
  for(int x:m.stream){f<<x<<(x?' ':'\n');n+=x==0;}
  f.close();
  need(f.good() && n==m.clauses,"DIMACS output");
  need(m.sat.solve()==20,"expected UNSAT");
  m.sat.close_proof_trace();
  ofstream out(argv[5]);
  out << m.vars << ' ' << m.clauses << '\n';
}
""")
def main():
    p=argparse.ArgumentParser()
    p.add_argument('fleet',type=Path)
    p.add_argument('dest',type=Path)
    p.add_argument('--prefix',type=Path,default=Path('/usr'))
    p.add_argument('--lib',type=Path)
    opt=p.parse_args()
    f=opt.fleet;dst=opt.dest;dst.mkdir(parents=True,exist_ok=True)
    source=dst/'trace.cpp';exe=dst/'trace'
    instrument(f/'src/flow.cpp',source)
    run('g++','-O3','-std=c++17','-I',opt.prefix/'include',source,opt.lib or opt.prefix/'lib/x86_64-linux-gnu/libcadical.a','-o',exe)
    for name in ['random_41001','random_41009']:
        rows=[json.loads(x) for x in (f/'raw'/(name+'.fleet')).read_text().splitlines()]
        q=rows[-1];prev=rows[-2]
        assert (q['decision'], q['T'],prev['cost'],prev['decision'])==('unsat',5,6,'sat')
        path=dst/(name+'.path')
        path.write_text('\n'.join(' '.join(map(str,v)) for v in prev['path'])+'\n')
        cnf=dst/(name+'.cnf'); proof=dst/(name+'.drat'); stats=dst/(name+'.stats')
        run(exe,f/'manifest'/(name+'.net'),path,cnf,proof,stats,timeout=660)
        assert [int(k) for k in stats.read_text().split()]==[q['vars'],q['clauses']]
        assert proof.stat().st_size>0
        print(name,'UNSAT',q['vars'],q['clauses'],proof.stat().st_size)
if __name__=='__main__':main()
