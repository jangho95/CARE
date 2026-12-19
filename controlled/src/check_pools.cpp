#define main archived_entrypoint
#include "coverage_lacam2_rev2.cpp"
#undef main
#include <cassert>
#include <iostream>
int main() {
  std::cout << "study,map,N,W,seed,pool_size,walk_accepted,component_fill\n";
  for(bool holdout: {true,false}){
    std::ifstream file(holdout ? "results/holdout/holdout_manifest.txt" : "results/extension/agent_scale_manifest.txt");
    assert(file);
    int count=0;
    for (int mi=0;mi<4;++mi){
      const auto &info=HOLDOUT_MAPS[mi];
      Graph graph(info.path); auto R=pg_largest_component(&graph);
      vector<std::pair<int,int>> cells;
      if (holdout) cells.push_back({30,40});
      else {
        for(int n: {64,128,256,500}) for(int w:{40,80,128}) cells.push_back({n,w});
        for(int n:{64,256,500}) cells.push_back({n,n});
      }
      for(auto [n,w]:cells) for(int seed=holdout?10000:41000; seed<(holdout?10030:41010); ++seed) {
        int size=holdout?3*w:w;
        uint64_t master=pg_key(0x40D0072026ULL,holdout?'H':'A',mi,0);
        uint64_t b=holdout?0:1000*n+w;
        auto RR=R;
        std::mt19937 p((uint32_t)pg_key(master,'P',seed,b));
        std::shuffle(RR.begin(),RR.end(),p);
        std::set<int> used;
        for(int i=0;i<n;++i) used.insert(RR[i]->id);
        vector<Vertex*> pool;
        std::mt19937 qr((uint32_t)pg_key(master,'Q',seed,b));
        for(int t=0;t<size*200 && (int)pool.size()<size;++t){
          Vertex *v=RR[n+qr()%6];
          int steps=qr()%6;
          for(int j=0;j<steps;j++) if(!v->neighbor.empty())v=v->neighbor[qr()%v->neighbor.size()];
          if(used.insert(v->id).second)pool.push_back(v);
        }
        int walk=pool.size();
        for(auto v:R){
          if((int)pool.size()==size)break;
          if(used.insert(v->id).second)pool.push_back(v);
        }
        assert((int)pool.size()==size);
        for(int t=0;t<size/w;t++){
          std::string key,map,pos,tag;
          int a0,a1,a2,offset,winlen;
          std::getline(file,key); std::istringstream hdr(key); hdr>>tag>>map>>a0>>a1>>a2;
          assert(tag=="WIN" && map==info.key);
          if(holdout){ hdr>>winlen; assert(a0==seed && a1==t && a2==w*t && winlen==w); }
          else {assert(a0==n && a1==w && a2==seed);}
          std::getline(file,pos); assert(pos.rfind("POS ",0)==0);
          if(t==0){
            std::istringstream start(pos);start>>tag;
            for(int i=0;i<n;i++){int r,c; start>>r>>c; assert(start && RR[i]->index==r*graph.width+c);}
          }
          std::getline(file,key); std::istringstream targets(key);targets>>tag;assert(tag=="TGT");
          for(int j=0;j<w;j++){
            int r,c; targets>>r>>c;
            assert(targets && pool[t*w+j]->index==graph.width*r+c);
          }
          assert(!(targets>>offset));count++;
        }
        std::cout<<(holdout?"holdout":"fleet")<<","<<info.key<<","<<n<<","<<w<<","<<seed<<","<<size<<","<<walk<<","<<size-walk<<"\n";
      }
    }
    std::string extra;
    assert(!(file>>extra));assert(count==(holdout?360:600));
    std::cerr<<count<<" target lists matched in order.\n";
  }
}
