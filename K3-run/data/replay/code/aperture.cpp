// T50. Use ONLY the order of selected names. C++17 binary64, no fast math.
#include <vector>
#include <random>
#include <numeric>
#include <cmath>
#include <algorithm>
#include <cstdint>
#include <cassert>
#include <limits>

using I=std::int16_t;
using V=std::vector<int>;
using U=std::uint64_t;
constexpr int MAX=128, CELLS=64;
struct Rng {
    std::mt19937_64 eng;
    Rng(unsigned dataset, unsigned q, unsigned group, unsigned design) {
        std::seed_seq seq{621500u,dataset,q,group,design};
        eng.seed(seq);
    }
    U draw(U n) {
        assert(n>0);
        U x, w;__uint128_t prod;
        do { x=eng();prod=(__uint128_t)x*n;w=(U)prod; } while(w<n && w<(-n)%n);
        return (U)(prod>>64);
    }
    // Partial Fisher-Yates. Start from any persistent permutation.
    void sample(V &p,int n,int *dest) {
        assert(n>=0 && (int)p.size()>=n);
        for(int i=0;i<n;i++){
            auto j=i+draw(p.size()-i);
            std::swap(p[i],p[j]);
            dest[i]=p[i];
        }
    }
};
inline int delta(const I *a,const I *b,int x,int y) {
    return int(a[x]>a[y])-int(b[x]>b[y]);
}
double inv(int n,int q,int k){
    if (n<k) return 0;
    assert(q>=k && q<=n);
    double w=1.; for(int i=0;i<k;i++)w*=double(n-i)/(q-i); return w;
}
inline double allpairs(int n,int q,const int *z,const I *c,const I *a,const I *b){
    // H2 = two endpoints. H3 and H4 sum of ordered products with 3 and 4 endpoints.
    int v[MAX]={}, y[CELLS]={}; I line[MAX][CELLS];
    for(int i=0;i<q;i++)std::fill(line[i],line[i]+CELLS,I(0));
    int k=0,A=0,B=0;
    for(int i=1;i<q;i++){
        const int x=z[i],X=c[x];
        for(int j=0;j<i;j++){
            const int w=z[j],Y=c[w];
            if (X==Y)continue;
            const int d=delta(a,b,x,w);
            if (!d)continue;
            k++;
            A+=2*d*(v[i]-v[j])+2;
            B+=2*d*(line[i][Y]-line[j][X])+2;
            v[i]+=d;v[j]-=d;
            line[i][Y]+=d;line[j][X]-=d;
        }
    }
    int W=0;
    for(int i=0;i<q;i++) y[c[z[i]]]+=v[i];
    for(int u:y)W+=u*u;
    return (inv(n,q,2)*(2*k)+inv(n,q,3)*(A+B-4*k)+inv(n,q,4)*(W-A-B+2*k))/(double(n)*n*n);
}
inline double focus(int n,int m,int r,int s,const int *z,const I *a,const I *b,double prob){
    int v[MAX]={};int k=0,t=0,A=0,B=0;
    for(int i=0;i<r;i++){
        int u=0;
        for(int j=0;j<s;j++){
            int d=delta(a,b,z[i],z[r+j]);
            u+=d; v[j]+=d; k+=d*d;
        }
        t+=u; A+=u*u;
    }
    for(int j=0;j<s;j++)B+=v[j]*v[j];
    double x1=inv(m,r,1),x2=inv(m,r,2),y1=inv(n-m,s,1),y2=inv(n-m,s,2);
    return (x1*y1*k+x1*y2*(A-k)+x2*y1*(B-k)+x2*y2*(t*t-A-B+k))/(double(n)*n*n*prob);
}
extern "C" double spot(int n,int q,const int *z,const I *cell,const I *a,const I *b,int cut,int m,double prob) {
    if(!cut)return allpairs(n,q,z,cell,a,b);
    return focus(n,m,cut,q-cut,z,a,b,prob);
}
extern "C" void panels(int n,int d,int q,const I *cell,const I *rank,
                       const int *pairs,int npair,int reps,unsigned dataset,unsigned group,int design,double *out){
    assert(4<=q && q<=n && q<=MAX && d<=CELLS && 4<=n && n<=4096);
    Rng rng(dataset,q,group,design);
    V all(n);
    std::iota(all.begin(),all.end(),0);
    std::vector<V> inside(d),outside(d);
    std::vector<U> cum;
    U S=0;
    if(design){
        for(int b=0;b<d;b++){
            for(int i:all)(cell[i]==b?inside[b]:outside[b]).push_back(i);
            U x=inside[b].size()*outside[b].size();
            assert(x && x*x<=std::numeric_limits<U>::max()-S);
            S+=x*x;cum.push_back(S);
        }
    }
    int z[MAX];
    for(int l=0;l<npair;l++){
        const I *a=rank+n*pairs[2*l],*b=rank+n*pairs[2*l+1];
        for(int j=0;j<reps;j++){
            if(!design){
                rng.sample(all,q,z);
                out[l*reps+j]=allpairs(n,q,z,cell,a,b);
            }else{
                U r=rng.draw(S);
                int h=int(std::upper_bound(cum.begin(),cum.end(),r)-cum.begin());
                int m=inside[h].size();
                int left=std::min(m,std::max(q/2,q-(n-m)));
                rng.sample(inside[h],left,z);rng.sample(outside[h],q-left,z+left);
                double prob=double(cum[h]-(h?cum[h-1]:0))/S;
                out[l*reps+j]=focus(n,m,left,q-left,z,a,b,prob);
            }
        }
    }
}

