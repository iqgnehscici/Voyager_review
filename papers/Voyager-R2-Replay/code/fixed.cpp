// T34. Integer conditional transform. C++20, signed 128-bit extension.
// No libm functions or floating point operations occur in the calculation.
// Index conventions and error propagation are documented in fixed.py and Detector.tex.
#include <array>
#include <algorithm>
#include <vector>
#include <cstdint>
#include <thread>
#include <atomic>
#include <cassert>
#include <cstdio>
#include <fstream>
#include <map>
#include <string>
using namespace std;
using I = int64_t;
using H = __int128_t;
constexpr I M=I(1)<<60;
static_assert(sizeof(I)==8 && sizeof(H)==16);
static_assert((H(-3)>>1)==-2);
using Vec=array<int,3>;
using Tile=array<Vec,3>;
using Pair=array<H,2>;
constexpr Vec perm[]={{0,1,2},{0,2,1},{1,2,0},{2,0,1},{1,0,2},{2,1,0}};
struct Z{ I x,y; };
struct Z2{ H x,y; };
struct G{ Vec ids; array<I,2> w; };
inline int mod(int a,int L){int k=a%L;return k<0?k+L:k;}
inline Z2 operator+(Z2 a,Z2 b){return {a.x+b.x,a.y+b.y};}
inline Z operator+(Z a,Z b){return {a.x+b.x,a.y+b.y};}
inline Z2 mult(Z a,Z b){return {H(a.x)*b.x-H(a.y)*b.y,H(a.x)*b.y+H(a.y)*b.x};}
inline Z2 scale(Z a,I w){return {H(w)*a.x,H(w)*a.y};}
inline I rnd(H z){return I((z+M/2)>>60);}
inline Z rnd(Z2 z){return {rnd(z.x),rnd(z.y)};}
inline Z cmp(Z a,Z b){return rnd(mult(a,b));}
inline Z divz(Z2 a,int k){return {I(a.x/(H(k)*M)),I(a.y/(H(k)*M))};}
inline Z conjz(Z a){return {a.x,-a.y};}
using Tables=vector<array<Z,2>>;
struct Work {
    int n,L,W,T,F;
    vector<Z> coeff;
    vector<G> groups;
    vector<int> reps;
    array<array<I,3>,2> prob;
    array<I,2> mass{};
    Work(int degree,ifstream &in): n(degree),L(n+1),W(n+2),T(n/3),F(L*L*L*L),coeff(L*L*L) {
        assert((n==6 || n==57) && F>0);
        for(auto& p:prob){
            for(auto& w:p){in>>w;assert(w>=0);}
            assert(p[0]+2*p[1]+3*p[2]<=(I(1)<<54));
        }
        for(int t=0;t<L;t++)for(int s=1;s<L;s++)for(int j=0;j<=s;j++){
            Z& z=coeff[(t*L+s)*L+j];
            in>>z.x>>z.y;assert(in && abs(z.x)<=M && abs(z.y)<=M);
            assert(j || (!z.x&&!z.y));assert(t || !z.y);
        }
        assert(root(0).x==M);
    }
    Z root(int t)const{return coeff[(t*L+1)*L+1];}
    template<class Fcn> void each(int s,Fcn fn)const{
        // All nonnegative 3 x 3 tables with both margins s, in lexicographic order.
        for(int a=0;a<=s;++a)for(int b=0;b<=s-a;++b)
        for(int c=0;c<=s-a;++c)for(int d=max(0,s-a-b-c);d<=s-max(b,c);++d)
            fn(a,b,c,d,((a*L+b)*L+c)*L+d);
    }
    void pulse(){
        // Accumulate the six predecessors, floor only once per output.
        // Only the coordinates touched on the current step are nonzero.
        map<Vec,Pair> merged;
        {
            vector<H> v(F),d(F);
            for(int g=0;g<2;g++){
                fill(v.begin(),v.end(),0);v[0]=H(1)<<70;
                for(int s=0;s<n;s++){
                    int shift[6];I wt[6];
                    for(int a=0;a<6;a++){
                        int p=a%3,q=(p+(a<3?1:2))%3;
                        shift[a]=((int(p==0)*L+int(q==0))*L+int(p==1))*L+int(q==1);
                        wt[a]=prob[g][a>=3?2:(s%3!=a)];
                    }
                    // Two alternating grids. Clear the destinations because the
                    // same four coordinates can be feasible at several margins.
                    each(s+1,[&](int,int,int,int,int i){d[i]=0;});
                    each(s,[&](int,int,int,int,int i){
                        H a=v[i]; if(a) for(int j=0;j<6;j++)d[i+shift[j]]+=a*wt[j];
                    });
                    each(s+1,[&](int,int,int,int,int i){d[i]>>=54;});
                    v.swap(d);
                }
                each(n,[&](int a,int b,int c,int e,int i){
                    if(!v[i])return;
                    Tile rows={Vec{a,b,n-a-b},Vec{c,e,n-c-e},Vec{n-a-c,n-b-e,a+b+c+e-n}};
                    // Sum all six permuted contributions, not just distinct triples.
                    for(auto q:perm){
                        Vec ids;
                        for(int j=0;j<3;j++)ids[j]=W*rows[j][q[0]]+rows[j][q[1]];
                        sort(ids.begin(),ids.end());
                        merged[ids][g]+=v[i];
                    }
                });
            }
        }
        for(auto &item:merged){
            G group;group.ids=item.first;
            for(int g=0;g<2;g++){
                group.w[g]=I(item.second[g]/(6*1024));
                mass[g]+=group.w[g];
            }
            if(group.w[0] || group.w[1])groups.push_back(group);
        }
        for(auto x:mass)assert(0<x && x<=M);
        fprintf(stderr,"n=%d groups=%zu lost-numerators=%lld/%lld over 2^60\n",n,groups.size(),
                (long long)(M-mass[0]),(long long)(M-mass[1]));
    }
    Tile decode(int u)const{
        Tile t{};
        for(int i=3;i>=0;i--){t[i/2][i%2]=u%L;u/=L;}
        return t;
    }
    template<class Fcn> void orbit(const Tile& t,Fcn fn)const{
        for(int pr=0;pr<2;pr++)for(auto q:perm){
            auto p=perm[pr];
            int j=0,k=0;
            for(int a=0;a<2;a++)for(int b=0;b<2;b++){
                int h=t[p[a]][q[b]]-t[p[2]][q[b]]-t[p[a]][q[2]]+t[p[2]][q[2]];
                j=j*L+mod(h,L);k=k*L+mod(-h,L);
            }
            fn(j,k);
        }
    }
    void prepare(){
        vector<int> who(F,-1);
        for(int u=0;u<F;++u)if(who[u]<0){
            reps.push_back(u);
            orbit(decode(u),[&](int i,int j){
                assert((who[i]<0 || who[i]==u) && (who[j]<0 || who[j]==u));
                who[i]=who[j]=u;
            });
            assert(who[u]==u);
        }
        fprintf(stderr,"frequency orbits %zu\n",reps.size());
    }
    // c destinations of type 2, c of type 1, n-2c of type 0.
    // At level s, i,j are colors remaining among s slots, sampling uniformly.
    void factor(Z* z,int c,const Tile& t)const{
        for(int i=0;i<=c;++i)for(int j=0;j<=c-i;++j)z[i*W+j]={M,0};
        for(int s=c+1;s<=n;++s){
            int a=(s<=2*c?1:0);
            const Z* x=&coeff[(t[a][0]*L+s)*L];
            const Z* y=&coeff[(t[a][1]*L+s)*L];
            const Z* r=&coeff[s*L];
            for(int i=s;i>=0;--i){
                Z q=x[i];
                for(int j=s-i;j>=0;--j){
                    int k=i*W+j;
                    z[k]=rnd(mult(z[k-W],q)+mult(z[k-1],y[j])+scale(z[k],r[s-i-j].x));
                }
            }
        }
    }
    void evaluate(Tables& out,int threads){
        atomic<int> next(0);
        auto worker=[&](){
            vector<Z> va(W*W+W+2),vb(W*W+W+2);
            Z* X=va.data()+W+1;Z* Y=vb.data()+W+1;
            for(;;){
                const int r=next.fetch_add(1); if(r>=int(reps.size()))break;
                if(r%25000==0)fprintf(stderr,"frequency %d\n",r);
                Tile t=decode(reps[r]);
                factor(X,T-2,t);factor(Y,T+1,t);
                Z2 s[2]={};
                for(auto &g:groups){
                    auto [i,j,k]=g.ids;
                    // Every factor has modulus at most 1+456/M.
                    Z u=cmp(cmp(X[i],Y[j]),Y[k])+cmp(cmp(Y[i],X[j]),Y[k])+cmp(cmp(Y[i],Y[j]),X[k]);
                    s[0]=s[0]+scale(u,g.w[0]);
                    s[1]=s[1]+scale(u,g.w[1]);
                }
                Z phase=root(mod(-T*(t[0][0]+t[0][1]+t[1][0]+t[1][1]),L));
                Z y[2]={cmp(divz(s[0],3),phase),cmp(divz(s[1],3),phase)};
                orbit(t,[&](int i,int j){
                    for(int g=0;g<2;++g){
                        Z z=y[g];if(i==j)z.y=0;
                        out[i][g]=z;out[j][g]=conjz(z);
                    }
                });
            }
        };
        vector<thread> pool;
        for(int j=0;j<threads;++j)pool.emplace_back(worker);
        for(auto& w:pool)w.join();
        for(int g=0;g<2;g++){
            assert(abs(mass[g]-out[0][g].x)<=1600 && out[0][g].y==0);
            out[0][g]={mass[g],0}; // use the exact DC coefficient
        }
    }
    void invert(Tables& a,int threads){
        // Each line is independent. Work in place only after copying an entire line.
        vector<Z> tw(L*L);
        for(int i=0;i<L;i++)for(int j=0;j<L;j++)tw[i*L+j]=root(mod(-i*j,L));
        for(int stride=1;stride<F;stride*=L){
            fprintf(stderr,"axis with stride %d\n",stride);
            auto worker=[&](int start){
                vector<array<Z,2>> v(L);
                for(int r=start;r<F/L;r+=threads){
                    int k=(r/stride)*stride*L+r%stride;
                    for(int i=0;i<L;i++)v[i]=a[k+i*stride];
                    for(int i=0;i<L;i++){
                        Z2 p{},q{};
                        for(int j=0;j<L;j++){
                            Z w=tw[i*L+j];p=p+mult(v[j][0],w);q=q+mult(v[j][1],w);
                        }
                        a[k+i*stride]={divz(p,L),divz(q,L)};
                    }
                }
            };
            vector<thread> pool;
            for(int j=0;j<threads;++j)pool.emplace_back(worker,j);
            for(auto& w:pool)w.join();
        }
    }
    void save(const Tables& a,const string& name){
        ofstream exact(name+".bin",ios::binary);
        int S=0;
        each(n,[&](int i,int j,int k,int h,int){
            int u=((mod(i-T,L)*L+mod(j-T,L))*L+mod(k-T,L))*L+mod(h-T,L);
            I p=a[u][0].x,q=a[u][1].x;
            exact.write((char*)&p,sizeof(p));exact.write((char*)&q,sizeof(q));++S;
        });
        exact.close();assert(exact);
        ofstream meta(name+".txt");
        meta<<n<<" "<<S<<" "<<groups.size()<<" "<<reps.size()<<" "<<M-mass[0]<<" "<<M-mass[1]<<"\n";
        meta.close();assert(meta);
    }
};
int main(int argc,char** argv){
    assert(argc==5);
    int n=stoi(argv[1]),p=stoi(argv[2]);assert(p>=1&&p<=8);
    ifstream in(argv[3]);
    Work job(n,in);
    job.pulse();job.prepare();
    Tables out(job.F);
    job.evaluate(out,p);job.invert(out,p);job.save(out,argv[4]);
}

