// Periodic event-driven equal-mass hard spheres. Each thread owns a single simulation.
// Rolling calendar with one prediction per particle and lazy partner invalidation.
// Neighbor lists are symmetric at reference coordinates, rebuilt upon shell exit.
// All unwrapped coordinates are kept. Short segments avoid losing elapsed-time precision.
#include <cmath>
#include <algorithm>
#include <cstdint>
#include <vector>
#include <random>
#include <stdexcept>
#include <immintrin.h>
using namespace std;
namespace {
struct V {
  double x,y,z;
  V operator+(V b)const{return{x+b.x,y+b.y,z+b.z};}
  V operator-(V b)const{return{x-b.x,y-b.y,z-b.z};}
  V operator*(double b)const{return{x*b,y*b,z*b};}
  double dot(V b)const{return x*b.x+y*b.y+z*b.z;}
  double n2()const{return dot(*this);}
};
struct alignas(64) P {V x; double t; V v; double r;};
struct alignas(32) Event {double when; int prev,next,partner; uint32_t then; int bucket; uint32_t epoch;};
constexpr int cap=64, nslot=8192;
struct alignas(64) Neigh { int ids[cap];};
struct Ref {V center; int n,prev,next,cell;};
struct System {
  int n,nc,method;
  double L,inv,skin,limit,rate,horizon;
  double time=0,virial=0,maxerr=0;
  int cur=0;
  long long collisions=0,stale=0,rebuilds=0,refresh=0,negs=0;
  vector<P> p;
  vector<Ref> ref;
  vector<Neigh> nn;
  vector<Event> e;
  vector<int> cells,bin;
  V mic(V a) const {
    return {a.x-L*nearbyint(a.x*inv),a.y-L*nearbyint(a.y*inv),a.z-L*nearbyint(a.z*inv)};
  }
  int coord(double x)const {double u=x*inv;return min(nc-1,int(nc*(u-floor(u))));}
  int cell(int x,int y,int z) const {return (((x+nc)%nc)*nc+(y+nc)%nc)*nc+(z+nc)%nc;}
  void link(int i,int k) {
    Ref &a=ref[i];
    a.cell=k;a.prev=-1;a.next=cells[k];cells[k]=i;
    if(a.next>=0) ref[a.next].prev=i;
  }
  void rebuild(int i,bool initial=false){
    Ref &a=ref[i];
    if(!initial){
      for(int k=0;k<a.n;k++){
        int j=nn[i].ids[k];
        int *arr=nn[j].ids;
        int q=0;while(q<ref[j].n&&arr[q]!=i)++q;
        if(q==ref[j].n)throw 15;
        arr[q]=arr[--ref[j].n];
      }
      if(a.prev<0) cells[a.cell]=a.next; else ref[a.prev].next=a.next;
      if(a.next>=0)ref[a.next].prev=a.prev;
      ++rebuilds;
    }
    a.center=p[i].x;a.n=0;
    int u=coord(a.center.x),v=coord(a.center.y),w=coord(a.center.z);
    for(int x=u-1;x<=u+1;x++)for(int y=v-1;y<=v+1;y++)for(int z=w-1;z<=w+1;z++){
      for(int j=cells[cell(x,y,z)];j>=0;j=ref[j].next){
        double cut=p[i].r+p[j].r+skin;
        if(mic(a.center-ref[j].center).n2()<cut*cut){
          if(a.n>=cap||ref[j].n>=cap)throw 11;
          nn[i].ids[a.n++]=j;nn[j].ids[ref[j].n++]=i;
        }
      }
    }
    link(i,cell(u,v,w));
  }
  inline void advance(int i){
    P &a=p[i];a.x=a.x+a.v*(time-a.t);a.t=time;
  }
  inline void erase(int i){
    Event &a=e[i];
    if(a.prev<0)bin[a.bucket]=a.next;else e[a.prev].next=a.next;
    if(a.next>=0)e[a.next].prev=a.prev;
  }
  inline void insert(int i,int partner,double dt){
    Event &a=e[i];
    if(dt>horizon){dt=horizon;partner=-2;}
    a.when=time+dt;
    int k=int(a.when*rate)&(nslot-1);
    a.bucket=k;a.prev=-1;a.next=bin[k];
    if(a.next>=0)e[a.next].prev=i;
    bin[k]=i;a.partner=partner;
    if(partner>=0)a.then=e[partner].epoch;
  }
  inline int peek() {
    while(bin[cur]<0)cur=(cur+1)&(nslot-1);
    int i=bin[cur]; double best=e[i].when;
    for(int j=e[i].next;j>=0;j=e[j].next){
      if(e[j].when<best){i=j;best=e[j].when;}
    }
    return i;
  }
  inline double exit_time(int i)const{
    const P &a=p[i];V dr=a.x-ref[i].center;
    double b=dr.dot(a.v),v2=a.v.n2(),delta=max(0.,limit-dr.n2());
    if(v2<1e-26)return horizon*2;
    double root=sqrt(b*b+delta*v2);
    return b>0?delta/(root+b):(root-b)/v2;
  }
  inline void scalar(int i,int k,double &dt,int &part){
    const P &a=p[i];
    for(;k<ref[i].n;k++){
      int j=nn[i].ids[k];const P &b=p[j];
      V d=mic((a.x-b.x)-b.v*(time-b.t)),dv=a.v-b.v;
      double q=-d.dot(dv);
      if(q<=0)continue;
      double sig=a.r+b.r,g=d.n2()-sig*sig;
      if(g>2*q*dt) continue;
      double v2=dv.n2(),disc=q*q-v2*g;
      if(disc<=0.)continue;
      double tt=g/(q+sqrt(disc));
      if(tt<dt){dt=max(0.,tt);part=j;}
    }
  }
  // Four independent roots using an AoS to SoA transpose. Infinite or negative
  // roots and particles moving apart are ineligible. Use a stable contact root.
  static inline void transpose4(__m256d &a,__m256d &b,__m256d &c,__m256d &d){
    auto t0=_mm256_unpacklo_pd(a,b),t1=_mm256_unpackhi_pd(a,b);
    auto t2=_mm256_unpacklo_pd(c,d),t3=_mm256_unpackhi_pd(c,d);
    a=_mm256_permute2f128_pd(t0,t2,0x20); b=_mm256_permute2f128_pd(t1,t3,0x20);
    c=_mm256_permute2f128_pd(t0,t2,0x31); d=_mm256_permute2f128_pd(t1,t3,0x31);
  }
  inline void batch(int i,double &dt,int &part){
    using A=__m256d;
    const P &a=p[i];int m=ref[i].n;
    int *ids=nn[i].ids;
    if(m&3)for(int h=m;h<((m+3)&~3);h++)ids[h]=ids[m-1];
    auto spl=[](double x){return _mm256_set1_pd(x);};
    const A z=spl(0.),len=spl(L),il=spl(inv),t=spl(time);
    const A px=spl(a.x.x),py=spl(a.x.y),pz=spl(a.x.z),pvx=spl(a.v.x),pvy=spl(a.v.y),pvz=spl(a.v.z);
    A best=spl(dt),index=spl(-1.);
    auto wrap=[&](A r){return r-len*_mm256_round_pd(r*il,_MM_FROUND_TO_NEAREST_INT|_MM_FROUND_NO_EXC);};
    int k=0;
    // Pad a final partial batch by a repeat of a valid neighbor.
    for(;k<m;k+=4){
      int a0=ids[k],a1=ids[k+1],a2=ids[k+2],a3=ids[k+3];
      const double* q0=&p[a0].x.x;const double* q1=&p[a1].x.x;
      const double* q2=&p[a2].x.x;const double* q3=&p[a3].x.x;
      A x=_mm256_load_pd(q0),y=_mm256_load_pd(q1),z0=_mm256_load_pd(q2),ts=_mm256_load_pd(q3);
      A u=_mm256_load_pd(q0+4),v=_mm256_load_pd(q1+4),w=_mm256_load_pd(q2+4),r=_mm256_load_pd(q3+4);
      transpose4(x,y,z0,ts);transpose4(u,v,w,r);
      A elapsed=t-ts;
      A dx=wrap((px-x)-u*elapsed),dy=wrap((py-y)-v*elapsed),dz=wrap((pz-z0)-w*elapsed);
      A vx=pvx-u,vy=pvy-v,vz=pvz-w,sig=r+spl(a.r);
      A q=z-(dx*vx+dy*vy+dz*vz),g=(dx*dx+dy*dy+dz*dz)-sig*sig;
      A disc=q*q-(vx*vx+vy*vy+vz*vz)*g;
      A valid=_mm256_and_pd(_mm256_cmp_pd(q,z,_CMP_GT_OQ),_mm256_cmp_pd(disc,z,_CMP_GT_OQ));
      if(!_mm256_movemask_pd(_mm256_and_pd(valid,_mm256_cmp_pd(g,spl(2.0000000001)*q*best,_CMP_LT_OQ)))) continue;
      A denom=q+_mm256_sqrt_pd(_mm256_max_pd(z,disc));
      A tt=_mm256_max_pd(g,z)/_mm256_blendv_pd(spl(1.),denom,valid);
      A take=_mm256_and_pd(valid,_mm256_cmp_pd(tt,best,_CMP_LT_OQ));
      best=_mm256_blendv_pd(best,tt,take);
      index=_mm256_blendv_pd(index,_mm256_cvtepi32_pd(_mm_load_si128((const __m128i*)(ids+k))),take);
    }
    alignas(32) double b[4],j[4];_mm256_store_pd(b,best);_mm256_store_pd(j,index);
    for(int h=0;h<4;h++)if(b[h]<dt){dt=b[h];part=int(j[h]);}
  }
  inline void predict(int i){
    double dt=exit_time(i);int partner=-1;
    if(method==1)batch(i,dt,partner);else scalar(i,0,dt,partner);
    insert(i,partner,dt);
  }
  inline void process(int i){
    if(e[i].when<time-1.e-10)throw 12;
    time=e[i].when;
    erase(i); advance(i);
    int j=e[i].partner;
    if(j<0){
      if(j==-1)rebuild(i);else ++refresh;
      predict(i);return;
    }
    if(e[j].epoch!=e[i].then){++stale;predict(i);return;}
    erase(j);advance(j);
    P &a=p[i],&b=p[j];
    V d=mic(a.x-b.x);
    double r=a.r+b.r,rr=d.n2();
    double q=(a.v-b.v).dot(d);
    maxerr=max(maxerr,abs(rr-r*r));
    if(maxerr>1.e-7||q>=1.e-8)throw 13;
    if(q>=0.)++negs;
    V impulse=d*(q/rr);
    a.v=a.v-impulse;b.v=b.v+impulse;
    virial-=q;++collisions;++e[i].epoch;++e[j].epoch;
    predict(i);predict(j);
  }
  System(int n_,double side,const double* rad,const V* pos,const V* vel,double sk,int mode,double factor):
    n(n_),nc(int(side/(1.+sk))),method(mode),L(side),inv(1./side),skin(sk),limit(.25*sk*sk),
    rate(n_*factor),horizon((nslot-4)/rate),p(n),ref(n),nn(n),e(n),cells(nc*nc*nc,-1),bin(nslot,-1){
    if(nc<3||skin<.01||!n||rate<1)throw 1;
    for(int i=0;i<n;i++){
      p[i]={pos[i],0.,vel[i],rad[i]};
      if(!(rad[i]>0.&&rad[i]<=.5))throw 2;
      rebuild(i,true);
    }
    for(int i=0;i<n;i++)predict(i);
  }
  void report(double now,V* x,V* v,double* stats){
    double temp=0,mingap=L;
    V com={0,0,0};
    for(int i=0;i<n;i++){
      x[i]=p[i].x+p[i].v*(now-p[i].t);v[i]=p[i].v;
      temp+=v[i].n2();com=com+v[i];
      if((x[i]-ref[i].center).n2()>limit+1.e-8)throw 16;
    }
    for(int i=0;i<n;i++)for(int k=0;k<ref[i].n;k++){
      int j=nn[i].ids[k];
      if(j>i)mingap=min(mingap,sqrt(mic(x[i]-x[j]).n2())-(p[i].r+p[j].r));
    }
    if(mingap< -1.e-7||!isfinite(temp))throw 14;
    double vals[11]={temp/(3*n),sqrt(com.n2())/n,double(collisions),virial,mingap,maxerr,double(stale),double(rebuilds),double(refresh),double(negs),time};
    copy(vals,vals+11,stats);
  }
  void run(int count,const double* times,V* pos,V* vel,double* stats,uint64_t seed){
    mt19937_64 rng(seed);normal_distribution<double> normal;
    double kick=seed?.01:1.e100;
    for(int f=0;f<count;f++){
      double t=times[f];
      if(t<time||t*rate>2.e9||!isfinite(t))throw 3;
      while(true){
        int i=peek();
        if(e[i].when>t && kick>t)break;
        if(kick<e[i].when){
          time=kick;kick+=.01;
          // peek() may have scanned past this unscheduled thermostat instant.
          // A freshly kicked particle can then collide before the old minimum.
          cur=int(time*rate)&(nslot-1);
          for(int s=0;s<max(1,n/100);s++){
            int j=int(uniform_int_distribution<int>(0,n-1)(rng));erase(j);advance(j);
            p[j].v={normal(rng),normal(rng),normal(rng)};
            ++e[j].epoch;predict(j);
          }
        } else process(i);
      }
      report(t,pos+f*n,vel+f*n,stats+f*11);
    }
  }
};
}
extern "C" __declspec(dllexport) int simulate(int n,double L,const double* radii,const V* x,const V* v,
    int count,const double* times,V* pos,V* vel,double* stats,uint64_t thermostat_seed,double skin,int mode,double factor){
  try{
    System sys(n,L,radii,x,v,skin,mode,factor);
    sys.run(count,times,pos,vel,stats,thermostat_seed);return 0;
  }catch(int k){return k;}catch(...){return 99;}
}
