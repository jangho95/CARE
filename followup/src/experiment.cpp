#define main phase2_unused_cli
#include "src/coverage_lacam2_phase2.cpp"
#undef main
#include <iomanip>
#include <stdexcept>
namespace follow {
using Clock = std::chrono::steady_clock;
using TP = Clock::time_point;
double elapsed(TP s) {return std::chrono::duration<double,std::milli>(Clock::now()-s).count();}
void require(bool v,const char* what) {if(!v) throw std::runtime_error(what);}
struct Maps {
 Graph* g[4]; int lim[4];
 Maps(){for(int m=0;m<4;++m){
    g[m]=new Graph(HOLDOUT_MAPS[m].path);
    require(!g[m]->V.empty(),"Missing map");
    lim[m]=20*(int)pg_largest_component(g[m]).size();
 }}
 ~Maps(){for(auto p:g) delete p;}
};
struct Case {
 const Phase2Win& w;
 Graph* g;
 Config st,tg;
 CovLaCAM val;
 int limit;
 uint64_t master;
 vector<vector<int>> dst,dtt;
 Case(Maps& maps,const Phase2Win& v,bool cross):w(v),g(maps.g[w.mi]),st(make_config(g,w.starts)),tg(make_config(g,w.targets)),
   val(g,st,tg,"coverage",0),limit(maps.lim[w.mi]),master(cross?pg_key(0x50D0072026ULL,w.dist=="clustered"?'C':'U',w.mi,0):pg_key(0x40D0072026ULL,'H',w.mi,0)),
   dst(30,vector<int>(40)),dtt(40,vector<int>(40)){
   require(w.W==40 && w.idx==w.win*40 && w.U>=w.L,"Input dimensions");
   PilotInstance p; p.starts=st; p.targets=tg;
   require(pg_fingerprint(p)==w.fp,"Fingerprint mismatch");
   WMask s=val.cover_w(st);
   require(w.L==std::max({val.h_bottleneck_w(st,s),val.h_pack_w(s),val.h_amst_w(st,s)}),"Root bound mismatch");
   for(int i=0;i<30;i++) for(int j=0;j<40;j++) dst[i][j]=val.D[j][st[i]->id];
   for(int i=0;i<40;i++) for(int j=0;j<40;j++) dtt[i][j]=val.D[i][tg[j]->id];
 }
 int seed(char tag) const {return pg_key(master,tag,(uint64_t)(w.seed*1000+w.idx),40)&0x7fffffffULL;}
 double rebuild(){
  auto t=Clock::now();
  CovLaCAM p(g,st,tg,"coverage",seed('C'),false,&val.D);
  p.use_pibt=true; p.heuristic="max_amst";
  auto x=p.greedy_route_seed(limit);
  CovLaCAM q(g,st,tg,"coverage",seed('T'),false,&val.D);
  q.use_pibt=true; q.heuristic="max_amst";
  auto y=q.searched_route_seed(limit,8);
  auto& z=(x.first<0 || (y.first>=0 && y.first<x.first))?y:x;
  require(z.first==w.U && val.validate_plan_w(w.U,z.second),"Initial plan mismatch");
  return elapsed(t);
 }
 struct Result{int u,attempts=0,accepted=0,late=0; double ms=0;};
 Result reseed(TP deadline_origin){
  auto t=Clock::now();
  Result r{w.U};
  for(int a=0;a<10 && elapsed(deadline_origin)<1000.;++a){
   uint64_t key=(uint64_t)w.seed*1000000ULL+(uint64_t)w.idx*100ULL+a;
   int s=pg_key(master,'X',key,40)&0x7fffffffULL;
   CovLaCAM p(g,st,tg,"coverage",s,false,&val.D);
   p.use_pibt=true; p.heuristic="max_amst";
   auto cand=p.searched_route_seed(limit,8);
   ++r.attempts;
   if(elapsed(deadline_origin)>1000.){r.late=1;break;}
   if(cand.first>=0 && cand.first<r.u){
    require(cand.first>=w.L && val.validate_plan_w(cand.first,cand.second),"Invalid improvement");
    if(elapsed(deadline_origin)>1000.){r.late=1;break;}
    r.u=cand.first;
    ++r.accepted;
   }
  }
  r.ms=elapsed(t);
  return r;
 }
};
void gate(const char* path,std::ofstream& out){
 vector<Phase2Win> wins;
 require(load_holdout_windows(path,wins),"Holdout parse");
 Maps maps;
 out<<"map,seed,win,fp,trial,slot,arm,U,L,cap_ms,raw,effective,care_ms,excess_ms,called,attempts,accepted,late_attempt,down_ms,total_ms,overrun,final_U,cert,cpu\n";
 const int caps[3]={0,1000,250};
 const char* names[3]={"blind","gate1000","gate250"};
 for(int trial=0;trial<3;++trial){
  int i=0;
  for(auto& w:wins){
   if(w.U==w.L) continue;
   Case c(maps,w,false);
   for(int slot=0;slot<3;++slot){
    int id=(i/2+trial+(i%2?2-slot:slot))%3;
    const int cap=caps[id];
    std::string raw="skipped",eff=raw;
    double care=0;
    int cert=0,called=0;
    Case::Result r{w.U};
    require(sched_getcpu()==0,"CPU drift");
    auto t=Clock::now();
    if(cap){
     auto j=route_judge(30,40,c.dst,c.dtt,w.U-1,10000,5000000,cap);
     if(j.outcome=="relaxation_feasible")
      require(verify_route_witness(j,30,40,w.U-1,c.dst,c.dtt),"Invalid gate witness");
     care=elapsed(t);
     raw=j.outcome;
     eff=care>cap?"undecided_timeout_postcheck":raw;
     cert=eff=="certified_by_route_relaxation";
    }
    if(!cert && elapsed(t)<1000.){
     called=1;
     r=c.reseed(t);
    }
    double total=elapsed(t);
    const auto cpu=sched_getcpu();
    require(cpu==0 && r.u<=w.U && r.u>=w.L,"Gate consistency");
    out<<HOLDOUT_MAPS[w.mi].key<<','<<w.seed<<','<<w.win<<','<<w.fp<<','<<trial<<','<<slot<<','<<names[id]<<','<<w.U<<','<<w.L<<','<<cap<<','<<raw<<','<<eff<<','<<care<<','<<std::max(0.,care-cap)<<','<<called<<','<<r.attempts<<','<<r.accepted<<','<<r.late<<','<<r.ms<<','<<total<<','<<(total>1000.)<<','<<r.u<<','<<cert<<','<<cpu<<std::endl;
   }
   ++i;
  }
  std::cerr<<"Trial "<<trial+1<<": "<<i<<" windows\n";
 }
}
void cross(const char* path,std::ofstream& out){

 vector<Phase2Win> wins;
 require(load_holdout_windows(path,wins) && wins.size()==240,"Distribution manifest");
 Maps maps;
 out<<"dist,map,seed,win,fp,arm,U_base,L,ab_ms,reseed_ms,attempts,accepted,late_attempt,U_sup,valid,root,raw,effective,care_ms,direct,loop_terminal,final_U,final_opt,adopts,loop_ms,cpu\n";
 int i=0;
 for(auto& w:wins){
  w.dist=i%2?"uniform":"clustered";
  Case c(maps,w,true);
  double ab=c.rebuild();
  Case::Result r{w.U};
  if(w.U>w.L)r=c.reseed(Clock::now());
  uint64_t hint=pg_key(c.master,'L',(uint64_t)(w.seed*1000+w.idx),40);
  for(int s=0;s<2;s++){
    bool stronger=(i/2+s)%2;
    int u=stronger?r.u:w.U;
    std::string raw,eff,term;
    double ms=0,lms=0;
    int direct=0,final_u=u,opt=0,adopts=0;
    run_care_direct_and_loop(c.g,c.st,c.tg,c.val.D,u,w.L,hint,1000.,raw,eff,ms,direct,term,final_u,opt,adopts,lms);
    int cpu=sched_getcpu();
    require(cpu==0 && w.L<=final_u && final_u<=u && u<=w.U,"Cross consistency");
    out<<w.dist<<','<<HOLDOUT_MAPS[w.mi].key<<','<<w.seed<<','<<w.win<<','<<w.fp<<','<<(stronger?"ABX":"AB")<<','<<w.U<<','<<w.L<<','<<ab<<','<<(stronger?r.ms:0)<<','<<(stronger?r.attempts:0)<<','<<(stronger?r.accepted:0)<<','<<(stronger?r.late:0)<<','<<u<<",1,"<<(u==w.L)<<','<<raw<<','<<eff<<','<<ms<<','<<direct<<','<<term<<','<<final_u<<','<<opt<<','<<adopts<<','<<lms<<','<<cpu<<std::endl;
  }
  ++i;
 }
}
}
int main(int argc,char**argv){
 try{
  using namespace follow;
  require(argc>=3,"Missing arguments");
  const std::string mode=argv[1];
  if(mode=="regression" && argc==4)return run_holdout_exec(argv[2],argv[3],0,4);
  require(sched_getcpu()==0,"Use taskset -c 0");
  if(mode=="manifest" && argc==3)return run_holdout_manifest(61000,60,argv[2]);
  require(argc==4,"Invalid arguments");
  require(!std::ifstream(argv[3]),"Output exists");
  std::ofstream output(argv[3]); output.exceptions(std::ios::failbit|std::ios::badbit);
  output<<std::setprecision(13);
  if(mode=="gate")gate(argv[2],output);
  else if(mode=="cross")cross(argv[2],output);
  else require(false,"Unknown mode");
  output.close();
 }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
 return 0;
}
