// Short, dependency-free periodic 3D NVE solver for the independent G2 experiment.
// Unit masses. The potential is energy shifted, not force shifted.
// Input/output positions are unwrapped. Rebuild when ANY site exceeds half the skin.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>
namespace {
struct Vec {
  double x,y,z;
  double size2()const {return x*x+y*y+z*z;}
  Vec operator+(Vec b)const{return{x+b.x,y+b.y,z+b.z};}
  Vec operator-(Vec b)const{return{x-b.x,y-b.y,z-b.z};}
  Vec operator*(double t)const{return{t*x,t*y,t*z};}
  void operator+=(Vec b){x+=b.x;y+=b.y;z+=b.z;}
  void operator-=(Vec b){x-=b.x;y-=b.y;z-=b.z;}
  Vec nearby(double L)const{return{x-L*std::nearbyint(x/L),y-L*std::nearbyint(y/L),z-L*std::nearbyint(z/L)};}
};
Vec read(const double*p){return {p[0],p[1],p[2]};}
void write(double*p,Vec v){p[0]=v.x;p[1]=v.y;p[2]=v.z;}
struct Pair{int j;Vec dx;};
struct System{
  int n,b,m;
  const int *types;
  double L,skin;
  double sig[3]={1,.8,.88},eps[3]={1,1.5,.5};
  std::vector<Vec> x,v,f,ref,disp;
  std::vector<int> head,next;
  std::vector<std::array<std::vector<Pair>,3>> pairs;
  bool built=false;
  int rebuilds=0;
  System(int num,double side,const int*sp,double sk):n(num),b(int(side/(2.5+sk))),m(b*b*b),types(sp),L(side),skin(sk),
        x(n),v(n),f(n),ref(n),disp(n),head(m),next(n),pairs(n){}
  int coord(double y)const{
    double d=y/L;return std::min(b-1,int((d-std::floor(d))*b));
  }
  int idx(int a,int c,int d)const{return ((a+b)%b*b+(c+b)%b)*b+(d+b)%b;}
  void build(){
    std::fill(head.begin(),head.end(),-1);
    for(int i=0;i<n;i++){
      int cid=idx(coord(x[i].x),coord(x[i].y),coord(x[i].z));
      next[i]=head[cid];head[cid]=i;
    }
    for(int i=0;i<n;i++){
      for(auto& a:pairs[i])a.clear();
      int u=coord(x[i].x),v1=coord(x[i].y),w=coord(x[i].z);
      for(int a=u-1;a<=u+1;a++)for(int c=v1-1;c<=v1+1;c++)for(int d=w-1;d<=w+1;d++){
        for(int j=head[idx(a,c,d)];j>i;j=next[j]){
          int k=types[i]+types[j];
          Vec dx=(x[i]-x[j]).nearby(L);
          double rc=2.5*sig[k]+skin;
          if(dx.size2()<rc*rc)pairs[i][k].push_back({j,dx});
        }
      }
    }
    ref=x;std::fill(disp.begin(),disp.end(),Vec{});
    built=true;rebuilds++;
  }
  double forces(){
    double d2=0.;
    for(int i=0;i<n;++i){disp[i]=x[i]-ref[i];d2=std::max(d2,disp[i].size2());}
    if(!built||d2>=.25*skin*skin)build();
    std::fill(f.begin(),f.end(),Vec{});
    double E=0.;
    constexpr double a=.4*.4*.4*.4*.4*.4,shift=a*(a-1);
    for(int i=0;i<n;i++){
      Vec di=disp[i],fi=f[i];
      for(int h=0;h<3;h++){
        const double s2=sig[h]*sig[h],rc2=6.25*s2,e=eps[h],g=24*e;
        double V=0.;
        for(const Pair& p:pairs[i][h]){
          int j=p.j;
          Vec r=p.dx+(di-disp[j]);double r2=r.size2();
          if(r2>=rc2)continue;
          double ir2=1./r2,q=s2*ir2,q6=q*q*q;
          V+=q6*(q6-1)-shift;
          Vec fij=r*(g*q6*ir2*(2.*q6-1));
          fi+=fij;f[j]-=fij;
        }
        E+=4*e*V;
      }
      f[i]=fi;
    }
    return E;
  }
  double kinetic()const{
    double K=0.;
    for(Vec a:v)K+=a.size2();
    return .5*K;
  }
};
}
extern "C" __declspec(dllexport) int simulate(int n,const double*x,const double*v,const int*types,double L,double dt,
                        double skin,int count,const int*steps,double*out,double*stats,double*f0){
  if(n<2||L<3*(2.5+skin)||dt<=0||skin<=0||count<1)return 1;
  System sys(n,L,types,skin);
  for(int i=0;i<n;i++){
    if(types[i]<0||types[i]>1)return 2;
    sys.x[i]=read(x+3*i);sys.v[i]=read(v+3*i);
  }
  double potential=sys.forces(),kinetic=sys.kinetic();
  for(int i=0;i<n;i++)write(f0+3*i,sys.f[i]);
  double E0=potential+kinetic,maxdev=0.,vmax=0.;
  int step=0;
  for(int z=0;z<count;z++){
    if(steps[z]<step)return 3;
    while(step<steps[z]){
      for(int i=0;i<n;i++){
        sys.v[i]+=sys.f[i]*(dt*.5);
        sys.x[i]+=sys.v[i]*dt;
      }
      potential=sys.forces();
      for(int i=0;i<n;i++)sys.v[i]+=sys.f[i]*(dt*.5);
      kinetic=sys.kinetic();
      if(!std::isfinite(potential+kinetic))return 4;
      maxdev=std::max(maxdev,std::abs(potential+kinetic-E0)/n);
      step++;
    }
    Vec com{};
    for(int i=0;i<n;i++){write(out+3*(z*n+i),sys.x[i]);com+=sys.x[i]-read(x+3*i);}
    vmax=std::max(vmax,std::sqrt(com.size2())/n);
    stats[6*z]=potential/n;stats[6*z+1]=kinetic/n;stats[6*z+2]=(potential+kinetic-E0)/n;
    stats[6*z+3]=maxdev;stats[6*z+4]=vmax;stats[6*z+5]=sys.rebuilds;
  }
  return 0;
}


