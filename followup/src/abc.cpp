#define main locked_main
#include "src/coverage_lacam2_phase3.cpp"
#undef main
#include <iomanip>
#include <stdexcept>
#include "delayed.inc"
using Mat=vector<vector<int>>;
static void check(bool value, const char* error) {if(!value)throw std::runtime_error(error);}
static RouteJudge call(char a,const Mat &ds,const Mat &tt,int t,double ms=1000.,long cap=5000000) {
  if(a=='A')return route_judge(ds.size(),tt.size(),ds,tt,t,10000,cap,ms);
  if(a=='B')return delayed<false>(ds.size(),tt.size(),ds,tt,t,10000,cap,ms);
  if(a=='C')return delayed<true>(ds.size(),tt.size(),ds,tt,t,10000,cap,ms);
  throw std::logic_error("arm");
}
static std::string final_out(const RouteJudge&j,double ms) {
  return ms>1000. ? "undecided_timeout_postcheck":j.outcome;
}
static void validate(const RouteJudge &j,const Mat&ds,const Mat&tt,int t) {
  if(j.outcome=="relaxation_feasible")
    check(verify_route_witness(j,ds.size(),tt.size(),t,ds,tt),"invalid witness");
  check(j.cuts==0 && j.iters<=1 && j.cut_list.empty(),"cut or restart");
}
static int tests() {
  Mat ds(2,vector<int>(3,1)),tt(3,vector<int>(3,2));
  for(int i=0;i<3;i++)tt[i][i]=0;
  for(char v:std::string("ABC")) {
    auto j=call(v,ds,tt,3);
    validate(j,ds,tt,3);
    check(j.outcome=="relaxation_feasible" && j.routes[0].size()==2 && j.routes[1].size()==1,"backtrack");
    if(v=='C')check(j.master_nodes==5,"C must visit the invalid leaf first");
    check(final_out(j,1000.001)=="undecided_timeout_postcheck","postcheck");
    check(call(v,ds,tt,3,1000,1).outcome=="undecided_node_cap","node cap");
    check(call(v,ds,tt,3,0).outcome=="undecided_timeout","deadline");
    auto c=call(v,Mat(1,ds[0]),tt,3);
    check(c.outcome=="certified_by_route_relaxation"&& c.cuts==0 && c.iters==1,"exhaustion");
  }
  Mat d(1,vector<int>(21,1)),m(21,vector<int>(21,2));
  for(int i=0;i<21;i++)m[i][i]=0;
  auto k=call('C',d,m,41);
  check(k.outcome=="undecided_hk_limit" && k.max_k==21 && k.hk_unknown==1,"k=21");
  std::map<uint64_t,int> memo;
  check(hk_exact(d[0],m,(1ULL<<20)-1,nullptr,memo)==39,"k=20");
  std::cerr<<"Boundary, late return, invalid first leaf and cap tests PASS\n";
  std::ifstream f("results/revision/phase1_d2.rmat"); std::string name; int total;
  check(bool(f>>name>>total)&&name=="ROUTE_MATRIX_V2"&&total==96,"D2");
  std::cout<<"name,arm,outcome\n";
  for(int p=0;p<total;p++){
    int n,w,t;check(bool(f>>name>>n>>w>>t),"D2 input");
    Mat a(n,vector<int>(w)),b(w,vector<int>(w));
    for(auto &r:a)for(int &x:r)f>>x;
    for(auto &r:b)for(int &x:r)f>>x;
    check(bool(f),"D2 matrix");
    for(char v: std::string("ABC")){
      auto j=call(v,a,b,t); validate(j,a,b,t);
      std::cout<<name<<","<<v<<","<<j.outcome<<"\n";
    }
  }
  return 0;
}
static int measure(const char* schedule,const char* outfile) {
  cpu_set_t cs; CPU_ZERO(&cs);
  check(!sched_getaffinity(0,sizeof(cs),&cs)&&CPU_COUNT(&cs)==1&&CPU_ISSET(0,&cs),"CPU affinity");
  std::ifstream sched(schedule);
  check(!std::ifstream(outfile).good(),"refusing to overwrite results");
  std::ofstream out(outfile);
  out<<std::setprecision(12)<<"trial,slot,arm,fingerprint,map,N,W,seed,rho,U,L_root,domain_mean,domain_max,raw,decision,ms,nodes,calls,hits,misses,max_k,hk_unknown,iters,cuts,cpu,witness\n";
  Graph* maps[4]={};
  for(int trial=1;trial<=3;trial++) {
    std::ifstream mf("results/scaling/scaling_manifest_practical.txt");
    #include "input.inc"
    std::string fingerprint, order; int round=0;
    check(bool(sched>>round>>fingerprint>>order) && trial==round && fp==fingerprint && order.size()==3,"order");
    for(int slot=0;slot<3;slot++) {
      char arm=order[slot];
      auto t0=std::chrono::steady_clock::now();
      auto j=call(arm,dst,dtt,T);
      if(j.outcome=="relaxation_feasible")check(verify_route_witness(j,N,W,T,dst,dtt),"witness");
      double ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-t0).count();
      check(j.cuts==0&&j.iters<=1&&j.cut_list.empty()&&sched_getcpu()==0,"invalid state");
      out<<trial<<","<<slot+1<<","<<arm<<","<<fp<<","<<mkey<<","<<N<<","<<W<<","<<seed<<","<<rho<<","<<U<<","<<L<<","<<dom_mean<<","<<dom_max<<","<<j.outcome<<","<<final_out(j,ms)<<","<<ms<<","<<j.master_nodes<<","<<j.hk_calls<<","<<j.hk_cache_hits<<","<<j.hk_cache_misses<<","<<j.max_k<<","<<j.hk_unknown<<","<<j.iters<<","<<j.cuts<<","<<sched_getcpu()<<",";
      if(j.outcome=="relaxation_feasible"){
        for(int i=0;i<N;i++)for(int t:j.routes[i])out<<i<<"."<<t<<" ";
      }
      out<<std::endl;check(out.good(),"writing");
    }
    ++eval_cnt;
  }
  check(eval_cnt==782,"population size");
  std::cerr<<"Trial "<<trial<<" completed\n";
  }
  for(auto g:maps)delete g;
  std::string extra;check(!(sched>>extra),"extra schedule row");
  return 0;
}
int main(int argc,char**argv) {
  if(argc==2&&std::string(argv[1])=="checks")return tests();
  if(argc==4&&std::string(argv[1])=="measure")return measure(argv[2],argv[3]);
  return locked_main(argc,argv);
}
