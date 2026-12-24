// Deterministic, seeded auxiliary descriptor. No production trajectory enters this calculation.
// Hard spheres remain within a ball of their own radius about their initial location.
#include <cmath>
#include <random>
#include <vector>
#include <algorithm>
#include <numeric>
#include <cstdint>
using namespace std;
struct V{double x,y,z; V operator+(V b)const{return{x+b.x,y+b.y,z+b.z};}V operator-(V b)const{return{x-b.x,y-b.y,z-b.z};}
    V operator*(double a)const{return{x*a,y*a,z*a};}double ss()const{return x*x+y*y+z*z;}};
struct Link{V r;double cut;int j;};
extern "C" __declspec(dllexport) int cages(int n,double L,const V* x,const double* rad,uint64_t seed,int warm,int sweeps,double step,V* m,double* variance,double* accept){
  mt19937_64 gen(seed);uniform_real_distribution<double> un(-step,step);
  vector<vector<Link>> links(n);vector<V> u(n);vector<double> ss(n);vector<int> ord(n);
  iota(ord.begin(),ord.end(),0);
  for(int i=0;i<n;i++)for(int j=0;j<i;j++){
    V r=x[i]-x[j];r.x-=L*nearbyint(r.x/L);r.y-=L*nearbyint(r.y/L);r.z-=L*nearbyint(r.z/L);
    double cut=rad[i]+rad[j];
    if(r.ss()<cut*cut-1.e-7)return 1;
    // Triangle inequality. No other pair can ever overlap inside these tethers.
    if(r.ss()<4*cut*cut+1.e-10){links[i].push_back({r,cut*cut,j});links[j].push_back({r*(-1),cut*cut,i});}
  }
  for(auto &a:links)sort(a.begin(),a.end(),[](auto b,auto c){return b.r.ss()-b.cut<c.r.ss()-c.cut;});
  for(int b=-warm;b<sweeps;b++){
    shuffle(ord.begin(),ord.end(),gen);
    for(int i:ord){
      V q=u[i]+V{un(gen),un(gen),un(gen)};
      bool ok=q.ss()<rad[i]*rad[i];
      if(ok)for(auto &a:links[i]){
        if((a.r+(q-u[a.j])).ss()<a.cut){ok=false;break;}
      }
      if(ok){u[i]=q;if(b>=0)accept[i]+=1.;}
      if(b>=0){m[i]=m[i]+u[i];ss[i]+=u[i].ss();}
    }
  }
  for(int i=0;i<n;i++){
    m[i]=m[i]*(1./sweeps);variance[i]=ss[i]/sweeps-m[i].ss();accept[i]/=sweeps;
  }return 0;
}
