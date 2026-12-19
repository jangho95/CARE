#include "abc_prefix.inc"
#include <climits>
int main(int argc,char**argv){
  if(argc==2&&std::string(argv[1])=="checks")return tests();
  if(argc!=2||std::string(argv[1])!="measure")return locked_main(argc,argv);
  cpu_set_t cs; CPU_ZERO(&cs);
  check(!sched_getaffinity(0,sizeof(cs),&cs)&&CPU_COUNT(&cs)==1&&CPU_ISSET(0,&cs),"CPU affinity");
  Graph* maps[4]={};
  std::ifstream mf("results/scaling/scaling_manifest_practical.txt");
  #include "input.inc"
    for(int slot=0;slot<4;slot++){
      std::string expect,code;
      check(bool(std::cin>>expect>>code)&&fp==expect,"input identity");
      if(code=="skip")continue;
      check(code.size()==2&&(code[0]=='B'||code[0]=='C')&&(code[1]=='5'||code[1]=='X'),"arm");
      const long cap=code[1]=='5'?5000000L:LONG_MAX;
      auto begin=std::chrono::steady_clock::now();
      auto j=call(code[0],dst,dtt,T,1000.,cap);
      if(j.outcome=="relaxation_feasible")check(verify_route_witness(j,N,W,T,dst,dtt),"witness");
      double ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-begin).count();
      check(j.cuts==0&&j.iters<=1&&j.cut_list.empty()&&sched_getcpu()==0,"restart or CPU");
      check(code[1]=='5'||j.outcome!="undecided_node_cap","cap");
      std::cout<<std::setprecision(14)<<fp<<","<<code<<","<<U<<","<<L<<","<<j.outcome<<","<<final_out(j,ms)<<","<<ms<<","<<j.master_nodes<<","<<j.hk_calls<<","<<j.hk_cache_hits<<","<<j.hk_cache_misses<<","<<j.max_k<<","<<j.hk_unknown<<","<<j.iters<<","<<j.cuts<<","<<sched_getcpu()<<",";
      if(j.outcome=="relaxation_feasible")for(int i=0;i<N;i++)for(int t:j.routes[i])std::cout<<i<<"."<<t<<" ";
      std::cout<<std::endl;
    }
    ++eval_cnt;
  }
  check(eval_cnt==782,"population");
  for(auto g:maps)delete g;
  return 0;
}
