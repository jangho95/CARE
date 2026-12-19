#define main archived_main
#include "src/coverage_lacam2_phase4.cpp"
#undef main
#include <iomanip>
#include <stdexcept>
using namespace std;
void require_ok(bool x,const char *what){if(!x)throw runtime_error(what);}
using Clock=chrono::steady_clock;
double dur(Clock::time_point t){return chrono::duration<double,milli>(Clock::now()-t).count();}
int main(int argc,char**argv){
  if(argc!=6)return 2;
  string mode=argv[1],arm=argv[4];
  int mi=stoi(argv[2]),seed=stoi(argv[3]),n=500,w=500;
  require_ok(mi>=0&&mi<4&&(arm=="fixed"||arm=="shuffle"||arm=="scaled"),"args");
  const auto &map=HOLDOUT_MAPS[mi];Graph g(map.path);
  auto R=pg_largest_component(&g),RR=R;
  require_ok(R.size()>=1000,"component");
  auto master=pg_key(0x40D0072026ULL,'A',mi,0);uint64_t b=1000*n+w;
  auto key=[&](char tag){return (uint32_t)pg_key(master,tag,seed,b);};
  mt19937 p(key('P')),q(key('Q')),f(key('F'));
  shuffle(RR.begin(),RR.end(),p);
  Config starts(RR.begin(),RR.begin()+n),targets;
  set<int> used;
  for(auto v:starts)used.insert(v->id);
  int centers=(arm=="scaled"?(w*6+39)/40:6);
  for(int i=0;i<200*w&&(int)targets.size()<w;i++){
    auto v=RR[n+q()%centers];int steps=q()%6;
    for(int j=0;j<steps;j++)if(!v->neighbor.empty())v=v->neighbor[q()%v->neighbor.size()];
    if(used.insert(v->id).second)targets.push_back(v);
  }
  int fill=w-(int)targets.size();
  if(arm!="fixed")shuffle(R.begin(),R.end(),f);
  for(auto v:R){
    if((int)targets.size()==w)break;
    if(used.insert(v->id).second)targets.push_back(v);
  }
  require_ok((int)targets.size()==w,"targets");
  PilotInstance pi;pi.starts=starts;pi.targets=targets;
  string fp=pg_fingerprint(pi);
  if(mode=="inputs"){
    cout<<"WIN "<<map.key<<" "<<n<<" "<<w<<" "<<seed<<" "<<centers<<" "<<fill<<" "<<fp<<"\nPOS";
    for(auto v:starts)cout<<" "<<v->index/g.width<<" "<<v->index%g.width;
    cout<<"\nTGT";
    for(auto v:targets)cout<<" "<<v->index/g.width<<" "<<v->index%g.width;
    cout<<endl;return 0;
  }
  cpu_set_t cs;CPU_ZERO(&cs);
  require_ok(mode=="run"&&!sched_getaffinity(0,sizeof(cs),&cs)&&CPU_COUNT(&cs)==1&&CPU_ISSET(0,&cs),"mode/affinity");
  ofstream path(argv[5]);path.exceptions(ios::failbit|ios::badbit);
  auto tick=Clock::now();
  CovLaCAM x(&g,starts,targets,"coverage",key('C')&0x7fffffff,true);
  x.use_pibt=true;x.heuristic="max_amst";
  auto a=x.greedy_route_seed_w(20*R.size());
  CovLaCAM y(&g,starts,targets,"coverage",key('T')&0x7fffffff,true);
  y.use_pibt=true;y.heuristic="max_amst";
  auto bplan=y.searched_route_seed_w(20*R.size(),8);
  auto &best=(a.first<0||(bplan.first>=0&&bplan.first<a.first))?bplan:a;
  CovLaCAM v(&g,starts,targets,"coverage",key('V')&0x7fffffff,true,&x.D);
  v.use_pibt=true;int u=best.first;
  require_ok(u<0||v.validate_plan_w(u,best.second),"invalid coverage plan");
  double supply=dur(tick);
  auto st=v.cover_w(starts);int l=max({v.h_bottleneck_w(starts,st),v.h_pack_w(st),v.h_amst_w(starts,st)});
  require_ok(u<0||u>=l,"bound");
  vector<vector<int>> ds(n,vector<int>(w)),dt(w,vector<int>(w));
  for(int j=0;j<w;j++){
    for(int i=0;i<n;i++)ds[i][j]=v.D[j][starts[i]->id];
    for(int i=0;i<w;i++)dt[i][j]=v.D[j][targets[i]->id];
  }
  double prep=dur(tick)-supply,ms=0;
  RouteJudgeG r;r.outcome=u<0?"no_plan":"root";
  if(u>l){
    auto begin=Clock::now();
    r=route_judge_g(n,w,ds,dt,u-1,10000,5000000,1000.);
    if(r.outcome=="relaxation_feasible")require_ok(verify_route_witness_g(r,n,w,u-1,ds,dt),"bad witness");
    ms=dur(begin);
  }
  for(int i=0;i<=u;i++){
    for(auto z:best.second.at(i))path<<z->index<<" ";
    path<<"\n";
  }
  path.close();
  require_ok(sched_getcpu()==0,"pinning");
  cout<<setprecision(14)<<fp<<","<<centers<<","<<fill<<","<<u<<","<<l<<","<<supply<<","<<prep<<","<<r.outcome<<","<<(ms>1000.?"undecided_timeout_postcheck":r.outcome)<<","<<ms<<","<<r.master_nodes<<","<<r.max_k<<","<<sched_getcpu()<<",";
  if(r.outcome=="relaxation_feasible")for(int i=0;i<n;i++)for(int j:r.routes[i])cout<<i<<"."<<j<<" ";
  cout<<endl;
}
