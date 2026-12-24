// T45. Four cumulative bins, independent launches, exact Poisson construction.
// Track only touched sites using an epoch-stamped linear-probing dictionary.
#include <array>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstring>
#include <iostream>
#include <random>
#include <vector>
#include <cstdint>
using namespace std;
using id_t64=int64_t;
using rng=mt19937_64;
using C=array<int,3>;
inline double unif(rng&g){return (g()>>11)*0x1.0p-53;}
struct Entry{int t=0;id_t64 site=0,src=0;C dest{},cur{};};
struct State{
    int m,l,a,epoch=0,capacity;
    id_t64 N;
    char law;
    vector<Entry> E;
    vector<array<id_t64,3>> hot;
    vector<array<id_t64,2>> dim;
    // Deltas, destination then source.
    int32_t K[3][16];
    bool audit;
    vector<id_t64> brute;
    C color(id_t64 id){
        int i=id/l,j=id%l,c=(i+l-j)%3,d=(i+j+2-(c==0))%3;
        bool in=i<a&&j<a;
        int w=(d==2?1:(d==1?3:0));
        bool r=i>=1&&j>=1&&i<a+2&&j<a+2;
        bool b=i>=1&&j>=1&&i<a/2+2&&j<a/2+2;
        return {in?c:d,r?w:c,in?(b?w:c):2};
    }
    State(int L,char type):m(L/3),l(L),a(l/2),capacity(m*128),N(id_t64(l)*l),law(type){
        int z=1;while(z<capacity)z*=2;
        capacity=z;E.resize(capacity);
        int nd,nt;cin>>nd>>nt;
        vector<int> used(N);
        for(int j=0;j<nd;++j){
            id_t64 x,y;cin>>x>>y;
            assert(x>=0&&y>=0&&x<N&&y<N&&!used[x]&&!used[y]&&x!=y);
            used[x]=1;used[y]=1;dim.push_back({x,y});
        }
        for(int j=0;j<nt;++j){
            id_t64 x,y,z;cin>>x>>y>>z;
            for(auto v:{x,y,z}){assert(v>=0&&v<N&&!used[v]);used[v]=1;}
            hot.push_back({x,y,z});
        }
        assert(cin && nd+2*nt==(type=='H'?6*m:0));
    }
    Entry& touch(id_t64 x){
        uint64_t a=(uint64_t)x*0x9e3779b97f4a7c15ULL;
        a=(a^(a>>31))&(capacity-1);
        while(E[a].t==epoch&&E[a].site!=x)a=(a+1)&(capacity-1);
        Entry& z=E[a];
        if(z.t!=epoch){z.t=epoch;z.src=z.site=x;z.dest=z.cur=color(x);}
        return z;
    }
    void put(Entry &d,const C &c,id_t64 src){
        for(int j=0;j<3;++j){
            --K[j][4*d.dest[j]+d.cur[j]];
            ++K[j][4*d.dest[j]+c[j]];
        }
        d.cur=c;d.src=src;
    }
    void flip(id_t64 x,id_t64 y){
        Entry& w=touch(x);Entry& v=touch(y);
        C old=w.cur;id_t64 id=w.src;
        put(w,v.cur,v.src);put(v,old,id);
        if(audit)swap(brute[x],brute[y]);
    }
    void turn(id_t64 x,id_t64 y,id_t64 z){
        Entry& w=touch(x);Entry& v=touch(y);Entry& u=touch(z);
        C old=w.cur;id_t64 id=w.src;
        put(w,u.cur,u.src);put(u,v.cur,v.src);put(v,old,id);
        if(audit){swap(brute[x],brute[y]);swap(brute[x],brute[z]);}
    }
    void run(rng& g){
        memset(K,0,sizeof K);++epoch;audit=(l==72&&((epoch-1)%128)<2);
        if(audit){brute.resize(N);for(id_t64 s=0;s<N;++s)brute[s]=s;}
        if(law=='H'){
            const double r=exp(-18.),p=(1-r*r)/6,t=(1-r)*(1-r)/6;
            for(auto& p:dim)if(unif(g)<(1-r)/2)flip(p[0],p[1]);
            for(auto& h:hot){
                double y=unif(g);
                if(y<3*p){
                    int j=y<p?0:(y<2*p?1:2);
                    flip(h[j],h[(j+1)%3]);
                }else if(y<3*p+t)turn(h[0],h[1],h[2]);
                else if(y<3*p+2*t)turn(h[0],h[2],h[1]);
            }
        }else{
            bool sw=(law=='S');
            int cnt=poisson_distribution<int>((sw?3:2)*m)(g);
            assert(3*cnt<capacity);
            for(int j=0;j<cnt;++j){
                id_t64 p=id_t64(unif(g)*N);
                int r=(p>=N-l?l:0),s=(p%l==l-1?l:0);
                id_t64 x=p+l-id_t64(r)*l,y=p+1-s;
                if(sw){
                    // Every undirected edge belongs to precisely one up triangle.
                    switch(int(3*unif(g))){
                    case 0:flip(x,y);break;case 1:flip(p,x);break;default:flip(p,y);
                    }
                }else{
                    bool up=(law=='U'||(law=='B'&&(g()&1)));
                    id_t64 z=(up?p:x+1-s);
                    if(g()&1)swap(x,y);
                    turn(z,x,y);
                }
            }
        }
        if(audit){
            int v[3][16]={};vector<int> count(N);
            for(id_t64 x=0;x<N;++x){
                C p=color(x),b=color(brute[x]);
                ++count[brute[x]];
                for(int j=0;j<3;++j){
                    --v[j][5*p[j]];++v[j][4*p[j]+b[j]];
                }
            }
            for(int u:count)assert(u==1);
            for(int j=0;j<3;++j)for(int u=0;u<16;++u)assert(v[j][u]==K[j][u]);
        }
        for(int j=0;j<3;++j)for(int x=0;x<4;++x){
            int r=0,c=0;
            for(int y=0;y<4;++y){
                int a=K[j][4*x+y];
                assert(x==y?a<=0:a>=0);
                if(j==0&&(x==3||y==3))assert(a==0);
                r+=a;c+=K[j][4*y+x];
            }
            assert(!r&&!c);
        }
        cout.write((char*)K,sizeof K);
    }
};
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int T;cin>>T;
    for(int j=0;j<T;++j){
        int id,l,n;char h;cin>>id>>l>>h>>n;
        assert(j==id&&n%32==0);
        State a(l,h);
        for(int b=0;b<32;++b){
            uint64_t seed;cin>>seed;assert(cin);
            rng g(seed);
            for(int t=0;t<n/32;++t)a.run(g);
        }
        cerr<<j<<" "<<l<<" "<<h<<" "<<n<<"\n";
    }
    assert(cout.good());
}

