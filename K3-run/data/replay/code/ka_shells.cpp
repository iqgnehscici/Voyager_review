// Shell sums from simultaneous replica counts. No trajectories or coordinates inferred.
// Each 32-bit word contains one return bit per independent velocity replica.
#include <algorithm>
#include <cstdint>
#include <cmath>
extern "C" int sum_shells(int n,int M,int lags,const double*x,double L,
    const uint32_t* masks,int64_t* counts,int64_t* sums){
  if(M>32||M<=1||lags>32||L<=12)return 1;
  auto wrap=[L](double z){return z-L*std::nearbyint(z/L);};
  const double r2=L*L/4.;
  for(int i=0;i<n;i++){
    const uint32_t* a=masks+i*lags;
    int pop[32]={0};
    for(int t=0;t<lags;t++)pop[t]=__builtin_popcount(a[t]);
    for(int j=0;j<i;j++){
      const double dx=wrap(x[3*i]-x[3*j]);
      const double dy=wrap(x[3*i+1]-x[3*j+1]);
      const double dz=wrap(x[3*i+2]-x[3*j+2]);
      const double d=dx*dx+dy*dy+dz*dz;
      int h=d>=r2?5:(d>=36?4:(d>=16?3:(d>=4?2:(d>=1?1:0))));
      counts[h]++;
      const uint32_t* b=masks+j*lags;
      int64_t* out=sums+h*lags;
      for(int t=0;t<lags;t++)out[t]+=M*__builtin_popcount(a[t]&b[t])-pop[t]*__builtin_popcount(b[t]);
    }
  }
  return 0;
}
