// Exact integer inversion and shared-endpoint counts. All site indices are local to one species.
// Launch order o is sorted from lowest score to highest, stable by site index.
#include <vector>
#include <algorithm>
#include <numeric>
#include <cstring>
#include <cstdint>
#include <immintrin.h>
using namespace std;
namespace {
inline long long inversions(const int *q,int n,int *tree){
    if(n<2)return 0;
    if(n<512){
      unsigned long long seen[8]={}; long long ans=0;
      for(int k=n-1;k>=0;k--){
        int v=q[k],b=v>>6;
        unsigned long long mask=1ull<<(v&63);
        for(int i=0;i<b;i++)ans+=__builtin_popcountll(seen[i]);
        ans+=__builtin_popcountll(seen[b]&(mask-1));seen[b]|=mask;
      }
      return ans;
    }
    fill(tree,tree+n+1,0);long long ans=0;
    for(int k=n-1;k>=0;k--){
       int x=q[k];for(int j=x;j>0;j-=j&-j)ans+=tree[j];
       for(int j=x+1;j<=n;j+=j&-j)tree[j]++;
    }return ans;
}
inline long long ssd(const short *a,const short *b,int m){
    // m <= 2048, maximum cell occupancy <= 1800.
    __m256i sum=_mm256_setzero_si256();int k=0;
    for(;k+16<=m;k+=16){
       __m256i v=_mm256_sub_epi16(_mm256_loadu_si256((const __m256i*)(a+k)),_mm256_loadu_si256((const __m256i*)(b+k)));
       sum=_mm256_add_epi32(sum,_mm256_madd_epi16(v,v));
    }
    alignas(32) int temp[8];_mm256_store_si256((__m256i*)temp,sum);
    long long z=0;for(int h=0;h<8;h++)z+=temp[h];
    for(;k<m;k++){int d=a[k]-b[k];z+=d*d;}
    return z;
}
int compute(int n,int L,int B,const int *c,const int *o,int pairs,const int *ii,const int *jj,
            int64_t *K,int64_t *AB,double *Y,int wantq){
    if(n<2||B<2||L<2||n>200000||pairs<1)return 1;
    vector<int> sizes(B+1),label(L*n),in(L*n),cross(L*n),marker(B),seq(n),tree(n+1);
    for(int h=0;h<n;h++)sizes[c[h]+1]++;
    int maxcell=*max_element(sizes.begin(),sizes.end());
    if(wantq&&maxcell>1800)return 2;
    partial_sum(sizes.begin(),sizes.end(),sizes.begin());
    for(int l=0;l<L;l++){
       fill(marker.begin(),marker.end(),0);
       for(int k=0;k<n;k++){
          int i=o[l*n+k],b=c[i];
          label[l*n+i]=k;in[l*n+i]=marker[b]++;
          cross[l*n+i]=k-in[l*n+i];
          Y[l*B+b]+=k+.5;
       }
    }
    for(int h=0;h<pairs;h++){
       int i=ii[h]*n,j=jj[h]*n;
       for(int k=0;k<n;k++)seq[k]=label[j+o[i+k]];
       K[h]=inversions(seq.data(),n,tree.data());
       int64_t A=0;
       for(int k=0;k<n;k++){
          seq[sizes[c[k]]+in[i+k]]=in[j+k];
          long long a=cross[i+k]-cross[j+k];A+=a*a;
       }
       for(int b=0;b<B;b++)K[h]-=inversions(seq.data()+sizes[b],sizes[b+1]-sizes[b],tree.data());
       AB[h]=A;
    }
    if(!wantq)return 0;
    // One row per launch, one count for every site and every other cell.
    int step=min(64,max(1,int(120000000LL/(L*n))));
    for(int lo=0;lo<B;lo+=step){
       int end=min(B,lo+step),m=end-lo;
       vector<short> counts(m),U((size_t)n*L*m);
       for(int l=0;l<L;l++){
          fill(counts.begin(),counts.end(),0);
          for(int k=0;k<n;k++){
             int a=o[l*n+k],b=c[a];
             short *u=U.data()+((size_t)l*n+a)*m;
             memcpy(u,counts.data(),m*sizeof(short));
             if(b>=lo&&b<end){u[b-lo]=0;counts[b-lo]++;}
          }
       }
       int len=n*m;
       for(int k=0;k<len;k+=2048){
          int count=min(2048,len-k);
          for(int h=0;h<pairs;h++){
             AB[h]+=ssd(U.data()+(size_t)ii[h]*len+k,U.data()+(size_t)jj[h]*len+k,count);
          }
       }
    }
    return 0;
}
}
extern "C" __declspec(dllexport) int wc(int n,int L,int B,const int *c,const int *o,int pairs,const int *ii,const int *jj,
            int64_t *K,int64_t *AB,double *Y,int wantq){
    try{return compute(n,L,B,c,o,pairs,ii,jj,K,AB,Y,wantq);}catch(...){return 9;}
}
