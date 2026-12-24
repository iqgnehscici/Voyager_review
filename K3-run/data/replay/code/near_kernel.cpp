// One heterogeneous crossing. Each input cell gives a random permutation of fixed counts.
// Terminal row 0 is distinguished. Rows 1,2 are exchangeable, as are all source colors.
#include <vector>
#include <array>
#include <algorithm>
#include <cmath>
#include <cassert>
#include <cstdint>
struct Z{double r,i;};
inline Z operator*(const Z a,const Z b){return {a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r};}
inline Z operator*(const Z a,double b){return {a.r*b,a.i*b};}
inline Z operator+(const Z a,const Z b){return {a.r+b.r,a.i+b.i};}
inline Z operator-(const Z a,const Z b){return {a.r-b.r,a.i-b.i};}
inline Z conj(Z a){return {a.r,-a.i};}
inline int mod(int x,int L){int y=x%L;return y<0?y+L:y;}
constexpr int P[][3]={{0,1,2},{0,2,1},{1,2,0},{2,0,1},{1,0,2},{2,1,0}};
void factor(Z* z,int n,int W,int b,int c,const Z* cis,const int t[][3]){
  // Fill cells in order 2,1,0; avoid overcounting identical carriers.
  for(int i=0;i<=c;++i)
    for(int j=0;j<=c-i;++j)z[i*W+j]={1.,0.};
  for(int s=c+1;s<=n;++s){
    const int a=(s<=b+c?1:0);
    const double r=1./s;
    Z c0=cis[t[a][0]],c1=cis[t[a][1]];
    for(int i=s;i>=0;--i){
      Z x=c0*(i*r);
      for(int j=s-i;j>=0;--j){
        int e=i*W+j;
        z[e]=x*z[e-W]+(c1*(j*r))*z[e-1]+z[e]*((s-i-j)*r);
      }
    }
  }
}
extern "C" long long nearcross(int n,int m,int move,const int* id,const double* w,Z* dest){
  const int L=n+1,W=n+2,T=n/3,F=L*L*L*L;
  assert(n%3==0 && n<=120 && move>=0 && 2*move<=T);
  std::vector<char> seen(F,0);
  std::vector<Z> v(W*W+W+2),r(W*W+W+2),cis(L);
  for(int t=0;t<L;++t)cis[t]={cos(2*acos(-1.)*t/L),sin(2*acos(-1.)*t/L)};
  long long orbit=0;
  for(int u=0;u<F;++u){
    if(seen[u])continue;
    ++orbit;
    int k=u,t[3][3]={};
    for(int p=3;p>=0;--p){t[p/2][p%2]=k%L;k/=L;}
    int sum=t[0][0]+t[0][1]+t[1][0]+t[1][1];
    Z* A=v.data()+W+1;Z* B=r.data()+W+1;
    int b=T-2*move,c=T+move;
    factor(A,n,W,b,b,cis.data(),t);
    factor(B,n,W,c,c,cis.data(),t);
    const Z A0=A[T*W+T],B0=B[T*W+T];
    Z s[3]={};
    // For an unordered triple of old rows, the special role can be assigned to
    // any row uniformly (symmetrized input). Subtract constant and linear pieces
    // in each row before summing signed weights, whose one-row laws cancel.
    for(int start=0;start<m;start+=64){
      Z block[3]={};
      const int stop=std::min(start+64,m);
      for(int r0=start;r0<stop;++r0){
        const int i=id[3*r0],j=id[3*r0+1],k=id[3*r0+2];
        const Z iA=A[i],jA=A[j],kA=A[k],iB=B[i],jB=B[j],kB=B[k];
        const Z raw=((iA*jB+jA*iB)*kB+(iB*jB)*kA);
        const Z a=iA-A0,b=jA-A0,c=kA-A0,x=iB-B0,y=jB-B0,z=kB-B0;
        const Z zip=(a*y+b*x)*kB+(a*z+b*z+c*(x+y))*B0+(x*y)*kA+((x+y)*z)*A0;
        block[0]=block[0]+raw*w[3*r0];
        block[1]=block[1]+raw*w[3*r0+1];
        block[2]=block[2]+zip*w[3*r0+2];
      }
      for(int h=0;h<3;++h)s[h]=s[h]+block[h];
    }
    const Z ct=cis[mod(-T*sum,L)]*(1./3.);
    for(int h=0;h<3;++h)s[h]=s[h]*ct;
    for(int pr=0;pr<2;++pr)for(auto &q:P){
      const auto& p=P[pr];
      int idx=0,inv=0,S=0;
      for(int i=0;i<2;++i)for(int j=0;j<2;++j){
        int v0=mod(t[p[i]][q[j]]-t[p[i]][q[2]]-t[p[2]][q[j]]+t[p[2]][q[2]],L);
        S+=v0;idx=idx*L+v0;inv=inv*L+mod(-v0,L);
      }
      if(seen[idx])continue;
      Z phase=cis[mod(T*S,L)];
      for(int h=0;h<3;++h){
        Z val=s[h]*phase;
        if(idx==inv)val.i=0.;
        dest[h*F+idx]=val;dest[h*F+inv]=conj(val);
      }
      seen[idx]=1;seen[inv]=1;
    }
  }
  return orbit;
}
