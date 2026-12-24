// T38c. Three color programmed experiments. One independent stream per sequence.
#include <cstdint>
#include <cmath>
#include <numeric>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>
#include <algorithm>
#include <array>
#include <cassert>
using namespace std;
using rng=mt19937_64;
inline double u(rng&r) {return (r()>>11)*0x1.0p-53;}
struct Event {
    int i,j,k;
    inline void act(int *a)const{
        if(k<0) swap(a[i],a[j]);
        else {int x=a[k];a[k]=a[j];a[j]=a[i];a[i]=x;}
    }
};
struct Seg {
    vector<Event> ev;
    vector<double> p;
    vector<int> alias;
    double mean;
    void load(){
        int N;
        double t;
        cin>>t>>N;assert(N>0);
        double sum=0;
        ev.resize(N);p.resize(N);alias.resize(N);
        for(int a=0;a<N;++a){
            int l,i,j,k=-1;cin>>l>>i>>j;
            if(l==3)cin>>k;
            cin>>p[a];
            ev[a]={i,j,k};sum+=p[a];assert(p[a]>0);
        }
        mean=t*sum;
        vector<int> large,small;
        for(int a=0;a<N;++a){
            p[a]*=N/sum;
            (p[a]<1?small:large).push_back(a);
        }
        while(!small.empty()&&!large.empty()){
            int i=small.back(),j=large.back();small.pop_back();large.pop_back();
            alias[i]=j;p[j]-=1.-p[i];
            (p[j]<1?small:large).push_back(j);
        }
        for(int a:large)p[a]=1;
        for(int a:small)p[a]=1;
    }
    inline void run(rng&r,int *a)const{
        int k=poisson_distribution<int>(mean)(r);
        int N=ev.size();
        for(int j=0;j<k;++j){
            double y=u(r)*N;
            int x=int(y);
            ev[y-x<p[x]?x:alias[x]].act(a);
        }
    }
};
using Prog=vector<Seg>;
int main(){
    int cases,B,L;
    cin>>cases>>B>>L;
    cout<<setprecision(17)<<"case,seq,L,first,nF,sF,ssF,sR,ssR\n";
    for(int ci=0;ci<cases;++ci){
        int id,n,nc;char kind;cin>>id>>n>>kind>>nc;
        assert(id==ci&&n*3<=192&&nc>0);
        vector<array<Prog,2>> cal(nc);
        for(auto&v:cal)for(auto&parts:v){int l;cin>>l;parts.resize(l);for(auto &s:parts)s.load();}
        for(int j=0;j<B;++j){
            uint64_t seed;cin>>seed;assert(cin);
            rng r(seed);
            double total[2]={},sq[2]={};
            double prod[5]={1,1,1,1,1};
            int nF=0,first=0;
            int a[192]={};
            double V=6.-2./n;
            for(int k=1;k<=L;++k){
                const auto &p=cal[int(u(r)*nc)];
                int rev=r()&1;
                for(int i=0;i<3*n;i+=3){
                    int b=rev?0:int(u(r)*3);
                    a[i]=b;a[i+1]=(b+1)%3;a[i+2]=(b+2)%3;
                }
                if(rev){
                    for(const auto &s:p[1])s.run(r,a);
                    if(kind=='D')for(int i=0;i<3*n;i+=3) Event{i,i+1,i+2}.act(a);
                }
                for(const auto&s:p[0])s.run(r,a);
                int K[3][3]={};
                for(int i=0;i<3*n;i++)++K[i%3][a[i]];
                double val;
                if(!rev){
                    // det(K)=n det(H K H^t)
                    int det=0;
                    for(int i=0;i<3;++i){
                        int x=(i+1)%3,y=(i+2)%3;
                        det+=K[0][i]*(K[1][x]*K[2][y]-K[1][y]*K[2][x]);
                    }
                    val=double(det)/(n*n);
                    nF++;
                }else if(kind=='U')val=double(K[0][0]+K[1][1]+K[2][2]-n)/(2*n);
                else val=double(K[1][0]+K[2][1]+K[0][2]-K[0][1]-K[1][2]-K[2][0])/(3*n);
                assert(abs(val)<=(!rev?n:1));
                total[rev]+=val;sq[rev]+=val*val;
                if(!first){
                    double W=rev?-2*val:2*val;
                    double sum=0;
                    for(int h=0;h<5;++h){
                        double b=.01*(1<<h),x=b*W;
                        prod[h]*=(1.+x+.5*x*x)/(1.+.5*V*b*b);
                        sum+=prod[h];
                    }
                    if(sum>=100)first=k;
                }
                if(k==64||k==256||k==1024||k==4096)
                    cout<<id<<','<<j<<','<<k<<','<<first<<','<<nF<<','<<total[0]<<','<<sq[0]<<','<<total[1]<<','<<sq[1]<<'\n';
            }
        }
        cerr<<ci<<" done\n";
    }
}
