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
