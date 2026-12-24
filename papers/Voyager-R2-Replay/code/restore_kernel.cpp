// T20. Four-dimensional conditional Fourier transform with exact frequency orbits.
// Positive characteristic function. Results transformed back by a forward FFT.
// No seeds, parallel reductions, tiny mass thresholds or FFT-dependent rounding of atoms.
#include <array>
#include <vector>
#include <algorithm>
#include <cmath>
#include <cassert>
#include <cstdint>
struct Z {double r,i;};
inline Z operator*(Z a,Z b){return {a.r*b.r-a.i*b.i,a.i*b.r+a.r*b.i};}
inline Z operator*(Z a,double b){return {a.r*b,a.i*b};}
inline Z operator+(Z a,Z b){return {a.r+b.r,a.i+b.i};}
inline Z operator-(Z a,Z b){return {a.r-b.r,a.i-b.i};}
inline Z conj(Z a){return {a.r,-a.i};}
inline int mod(int x,int L){int y=x%L;return y<0?y+L:y;}
constexpr int P[][3]={{0,1,2},{1,2,0},{2,0,1},{1,0,2},{0,2,1},{2,1,0}};
// dest[h,L^4] interleaved real and imaginary. Row ids are x0*(n+2)+x1, nonnegative.
extern "C" long long restore(int n,int m,int h,const int* id,const int* signedflag,const double* w,Z* dest){
  const int L=n+1,W=n+2,T=n/3,F=L*L*L*L;
  assert(n%3==0 && h<=20);
  std::vector<char> seen(F,0);
  std::vector<Z> v(W*W+W+2),cis(L);
  for(int t=0;t<L;++t)cis[t]={cos(2*acos(-1.)*t/L),sin(2*acos(-1.)*t/L)};
  long long orbit=0;
  for(int u=0;u<F;++u){
    if(seen[u])continue;
    ++orbit;
    int k=u,t[3][3]={};
    for(int p=3;p>=0;--p){t[p/2][p%2]=k%L;k/=L;}
    int sum=t[0][0]+t[0][1]+t[1][0]+t[1][1];
    // Build Q(frequency, row margins). Consume the last destination group (all weight 1) first.
    Z* z=v.data()+W+1;
    for(int i=0;i<=T;++i)for(int j=0;j<=T-i;++j)z[i*W+j]={1.,0.};
    for(int s=T+1;s<=n;++s){
      const int a=(s<=2*T?1:0);
      const double r=1./s;
      Z c0=cis[t[a][0]],c1=cis[t[a][1]];
      for(int i=s;i>=0;--i){
        Z x=c0*(i*r);
        for(int j=s-i;j>=0;--j){
          const int e=i*W+j;
          z[e]=x*z[e-W]+(c1*(j*r))*z[e-1]+z[e]*((s-i-j)*r);
        }
      }
    }
    // All single-row marginals cancel exactly in signed contrast channels.
    // Subtract the constant and the three linear terms about the balanced row.
    Z b=z[T*W+T],a[20]={};
    for(int start=0;start<m;start+=64){
      Z block[20]={};
      const int stop=std::min(start+64,m);
      for(int r=start;r<stop;++r){
        Z i=z[id[3*r]],j=z[id[3*r+1]],l=z[id[3*r+2]];
        Z raw=(i*j)*l, x=i-b, y=j-b, zz=l-b;
        Z signedpart=(x*y)*l+((x+y)*zz)*b;
        for(int f=0;f<h;++f){
          Z val=signedflag[f]?signedpart:raw;
          block[f]=block[f]+val*w[h*r+f];
        }
      }
      for(int f=0;f<h;++f)a[f]=a[f]+block[f];
    }
    Z ct=cis[mod(-T*sum,L)];
    for(int f=0;f<h;++f)a[f]=a[f]*ct;
    for(auto &p:P)for(auto &q:P){
      int idx=0,inv=0,S=0;
      for(int i=0;i<2;++i)for(int j=0;j<2;++j){
        int v0=mod(t[p[i]][q[j]]-t[p[i]][q[2]]-t[p[2]][q[j]]+t[p[2]][q[2]],L);
        S+=v0;idx=idx*L+v0;inv=inv*L+mod(-v0,L);
      }
      if(seen[idx])continue;
      Z phase=cis[mod(T*S,L)];
      for(int f=0;f<h;++f){
        Z val=a[f]*phase;
        if(idx==inv)val.i=0.;
        dest[f*F+idx]=val;dest[f*F+inv]=conj(val);
      }
      seen[idx]=1;seen[inv]=1;
    }
  }
  return orbit;
}
