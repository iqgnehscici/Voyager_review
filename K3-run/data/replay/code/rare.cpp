// T44. Four cumulative bins, independent launches, exact Poisson construction.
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
using C=array<int,4>;
inline double unif(rng&g){return (g()>>11)*0x1.0p-53;}
struct Entry{int t=0;id_t64 site=0,src=0;C dest{},cur{};};
struct State{
    int q,m,l,a,k,epoch=0,capacity;
    id_t64 N;
    char law;
    vector<Entry> E;
    vector<array<id_t64,3>> hot;
    // Deltas, destination then source.
    int32_t K[9][16],Z[2][2];
    bool audit;
    vector<id_t64> brute;
    C color(id_t64 id){
        int i=id/l,j=id%l,c=(i+l-j)%3,d=(i+j+2-(c==0))%3;
        bool in=i<a&&j<a;
        int w=(d==2?1:(d==1?3:0));
        int u=i%(3*q),v=j%(3*q);
        bool r=i>=1&&j>=1&&i<a+2&&j<a+2;
        bool p=u>=1&&v>=1&&u<5&&v<5;
        bool b=i>=2&&j>=2&&i<a+2&&j<a+2;
        return {in?w:(c==0&&((i+j)&1)?3:c),r?w:c,p?w:c,b?w:c};
    }
    State(int Q,int K1,char type):q(Q),m(q*q*q*q),l(K1*m),a(l/q),k(K1),capacity(m*128),N(id_t64(l)*l),law(type){
        int z=1;while(z<capacity)z*=2;
        capacity=z;E.resize(capacity);
        if(law!='H')return;
        int cnt[3]={},in=0,even=0,odd=0;
        for(int inside=1;inside>=0;--inside){
            int want=inside?q*q:m-q*q;
            int need=want;
            for(int i=0;i<l&&need;i+=12)for(int j=0;j<l&&need;j+=12){
                if(int(i<a&&j<a)!=inside)continue;
                int off=3*((want-need)%2);
                for(int p:{1,5,9}){
                    int u=i+p,v=j+1+off;
                    id_t64 b=id_t64(u)*l+v;
                    ++cnt[(u+l-v)%3];in+=inside;
                    array<id_t64,3>A{b+l+1,b+l,b+1};hot.push_back(A);
                    if(!inside)for(auto e:A){
                        int g=color(e)[0];even+=(g==0);odd+=(g==3);
                    }
                }
                --need;
            }
            assert(!need);
        }
        assert(in==3*q*q&&even==odd&&2*even==3*(m-q*q));
        for(int t:cnt)assert(t==m);
        vector<id_t64> v;
        for(auto &h:hot)for(auto t:h)v.push_back(t);
        sort(v.begin(),v.end());
        assert(*v.rbegin()<N&&adjacent_find(v.begin(),v.end())==v.end());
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
        for(int j=0;j<4;++j){
            --K[j][4*d.dest[j]+d.cur[j]];
            ++K[j][4*d.dest[j]+c[j]];
        }
        d.cur=c;d.src=src;
    }
    bool inside(id_t64 i){return i/l<a&&i%l<a;}
    void add(const C& d,const C& c,bool internal){
        for(int j=0;j<4;++j){
            --K[4+j][5*d[j]]; ++K[4+j][4*d[j]+c[j]];
        }
        if(internal){--K[8][5*d[0]]; ++K[8][4*d[0]+c[0]];}
    }
    void flip(id_t64 x,id_t64 y){
        Entry& w=touch(x);Entry& v=touch(y);
        bool ok=inside(x)==inside(y);
        add(w.dest,v.dest,ok);add(v.dest,w.dest,ok);
        C old=w.cur;id_t64 id=w.src;
        put(w,v.cur,v.src);put(v,old,id);
        if(audit)swap(brute[x],brute[y]);
    }
    void turn(id_t64 x,id_t64 y,id_t64 z){
        Entry& w=touch(x);Entry& v=touch(y);Entry& u=touch(z);
        bool ok=inside(x)==inside(y)&&inside(x)==inside(z);
        add(w.dest,u.dest,ok);add(v.dest,w.dest,ok);add(u.dest,v.dest,ok);
        if(law!='H')for(int j=1;j<=2;++j){
            int r=w.dest[j],s=v.dest[j],t=u.dest[j];
            if(r!=3&&s!=3&&t!=3)continue;
            int h=(r==3)+(s==3)+(t==3);
            if(h==3)continue;
            if(r==s||s==t||t==r){
                assert(r!=2&&s!=2&&t!=2&&law!='D');
                Z[j-1][1]+=(r==0||s==0||t==0)?2:-2;
            }else{
                assert(r+s+t==4&&law!='U');
                Z[j-1][0]+=(r==3?s:(s==3?t:r))==0?1:-1;
            }
        }
        C old=w.cur;id_t64 id=w.src;
        put(w,u.cur,u.src);put(u,v.cur,v.src);put(v,old,id);
        if(audit){swap(brute[x],brute[y]);swap(brute[x],brute[z]);}
    }
    void run(rng& g){
        memset(K,0,sizeof K);memset(Z,0,sizeof Z);++epoch;audit=(q==2&&((epoch-1)%128)<2);
        if(audit){brute.resize(N);for(id_t64 s=0;s<N;++s)brute[s]=s;}
        if(law=='H'){
            const double r=exp(-18.),p=(1-r*r)/6,t=(1-r)*(1-r)/6;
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
            int v[4][16]={};vector<int> count(N);
            for(id_t64 x=0;x<N;++x){
                C p=color(x),b=color(brute[x]);
                ++count[brute[x]];
                for(int j=0;j<4;++j){
                    --v[j][5*p[j]];++v[j][4*p[j]+b[j]];
                }
            }
            for(int u:count)assert(u==1);
            for(int j=0;j<4;++j)for(int u=0;u<16;++u)assert(v[j][u]==K[j][u]);
        }
        for(int j=0;j<9;++j)for(int x=0;x<4;++x){
            int r=0,c=0;
            for(int y=0;y<4;++y){
                int a=K[j][4*x+y];
                assert(x==y?a<=0:a>=0);

                r+=a;c+=K[j][4*y+x];
            }
            assert(!r&&!c);
        }
        if(law!='H'&&law!='S')for(int j=1;j<=2;++j){
            auto k=K[4+j];assert(k[3]-k[12]==Z[j-1][0]);
            assert(k[3]+k[12]-k[7]-k[13]==Z[j-1][1]);
        }
        cout.write((char*)K,sizeof K);
    }
};
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int T;cin>>T;
    for(int j=0;j<T;++j){
        int id,q,k,n;char h;cin>>id>>q>>k>>h>>n;
        assert(j==id&&n%32==0);
        State a(q,k,h);
        for(int b=0;b<32;++b){
            uint64_t seed;cin>>seed;assert(cin);
            rng g(seed);
            for(int t=0;t<n/32;++t)a.run(g);
        }
        cerr<<j<<" "<<q<<" "<<k<<" "<<h<<" "<<n<<"\n";
    }
    assert(cout.good());
}

