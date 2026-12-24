// T40. Independent batches with fixed streams. All orientations are sampled at event times.
#include <algorithm>
#include <random>
#include <vector>
#include <thread>
#include <cassert>
#include <iostream>
#include <cmath>
#include <cstdint>
#include <array>
using namespace std;
using rng=mt19937_64;
inline double U(rng&g){return double(g()>>11)*0x1.0p-53;}
struct Geometry{
    int N,n;
    vector<array<int,4>> sq;
    vector<int> col;
    Geometry(int l):N(l*l),n(N/3),sq(N),col(N){
        for(int i=0;i<N;++i){
            int yp=(i%l==l-1)?1-l:1;
            int xp=i>=N-l?l-N:l;
            sq[i]={i,i+xp+yp,i+xp,i+yp};
            col[i]=(i/l+l-i%l)%3;
        }
        assert(l%3==0);
    }
};
struct Record{int32_t D,net,r0,r1;};
static_assert(sizeof(Record)==16);
void gen(const Geometry& G,double x,double u,int m,uint64_t seed,Record* out){
    rng g(seed);
    const int N=G.N;
    // initial location is tagged by storing the trajectory number and color in one word
    vector<int> val(N);
    poisson_distribution<int> count(2*G.n*x);
    for(int iter=1;iter<=m;++iter){
        int K[3]={G.n,G.n,G.n};int net=0;
        int epoch=iter<<2;
        auto change=[&](int t,int sign){
            int j=G.col[t];
            if((val[t]&~3)!=epoch)val[t]=epoch|j;
            int v=val[t]&3;
            if(v==j)K[j]+=sign;
            else if((j+2)%3==v)net+=sign;
            else net-=sign;
        };
        int k=count(g);
        for(int e=0;e<k;++e){
            auto S=G.sq[int(U(g)*N)];
            int i=S[U(g)>=(1+u)/2],j=S[2],a=S[3];
            if(g()&1)swap(j,a);
            change(i,-1);change(j,-1);change(a,-1);
            int r=val[i];val[i]=val[a];val[a]=val[j];val[j]=r;
            change(i,1);change(j,1);change(a,1);
        }
        if(iter==1){
            int B[3]={};int v=0;
            for(int i=0;i<N;++i){
                int c=G.col[i],t=(val[i]>>2)==iter?val[i]&3:c;
                if(t==c)B[c]++;else v+=(c+2)%3==t?1:-1;
            }
            assert(v==net&&equal(B,B+3,K));
        }
        int D=N-K[0]-K[1]-K[2];
        assert(D>=abs(net)&&net%3==0);
        out[iter-1]={D,net,K[0]-K[2],K[1]-K[2]};
    }
}
int main(int argc,char**argv){
    ios_base::sync_with_stdio(false);
    int count;cin>>count;
    int num=argc==2?atoi(argv[1]):2;assert(num>=1&&32%num==0);
    for(int k=0;k<count;k++){
        int id,l,m;double x,u;
        cin>>id>>l>>x>>u>>m;
        assert(id==k&&m%32==0&&m>0);
        Geometry G(l);
        for(int it=0;it<32;it+=num){
            vector<thread> pool;
            vector<Record> block(num*(m/32));
            for(int j=0;j<num;++j){
                uint64_t seed;cin>>seed;assert(cin);
                pool.emplace_back(gen,cref(G),x,u,m/32,seed,block.data()+j*(m/32));
            }
            for(auto&t:pool)t.join();
            cout.write((const char*)block.data(),sizeof(Record)*block.size());
            if(it+num==32||m>1000000)cerr<<id<<" batches "<<it+num<<" of 32\n";
        }
    }
    assert(cout.good());
}
