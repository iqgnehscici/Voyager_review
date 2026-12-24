// T36. Direct Q96 subprobabilities + integer Johnson distance transform.
// The input consists of floors of the three per-tile masses at Q96.
// A terminal atom is uint384 / [2^96 binom(n,n/2)^2], no negative clipping.
// Build with c++ -std=c++20 -O3 split.cpp -o split (assertions mandatory).
#include <algorithm>
#include <array>
#include <cassert>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error "Integer certificates require assertions."
#endif
using namespace std;
using U=uint64_t;
using H=__uint128_t;
constexpr H ONE=H(1)<<96;
constexpr int W=6;
static_assert(endian::native==endian::little);
struct Big{
    U x[W]{};
    void set(H a){x[0]=U(a);x[1]=U(a>>64);}
    void acc(const Big& a,unsigned b){
        H c=0;
        for(int i=0;i<W;i++){c+=H(a.x[i])*b+x[i];x[i]=U(c);c>>=64;}
        assert(!c);
    }
    void sub(const Big& a,unsigned b){
        H c=0;
        for(int i=0;i<W;i++){
            c+=H(a.x[i])*b;
            U old=x[i];x[i]-=U(c);
            c=(c>>64)+(old<U(c));
        }
        assert(!c);
    }
    void divide(unsigned b){
        H rem=0;
        for(int i=W-1;i>=0;i--){
            // Use four-byte chunks so the dividend always fits in a machine word.
            U c=(U(rem)<<32)+(x[i]>>32);
            U d=((c%b)<<32)+uint32_t(x[i]);
            x[i]=((c/b)<<32)+(d/b);
            rem=d%b;
        }
        assert(!rem);
    }
    bool operator==(const Big& a)const{
        for(int i=0;i<W;i++)if(a.x[i]!=x[i])return false;
        return true;
    }
};
static_assert(sizeof(Big)==8*W);
H mul(H a,H b){
    H mask=(H(1)<<48)-1;
    H r=a>>48,s=a&mask,t=b>>48,u=b&mask;
    return r*t+((r*u+s*t+((s*u)>>48))>>48);
}
struct Work{
    int n,l,w,nr;
    vector<int> z;
    vector<H> prob;
    array<H,3> pa{};
    int zip(int a,int b){return z[a*l+b];}
    int index(int a,int b,int c,int d){return zip(a,b)*nr+zip(c,d);}
    Work(int n,ifstream& in):n(n),l(n+1),w(n+3),nr((n+1)*(n+2)/2),z(l*l,-1),prob(nr*nr){
        assert(n%6==0 && n>=6 && n<=120);
        int ctr=0;
        for(int a=0;a<=n;a++)for(int b=0;b<=n-a;b++)z[a*l+b]=ctr++;
        assert(ctr==nr);
        for(H& v:pa){
            U u,t;in>>u>>t;assert(in);
            v=(H(u)<<64)+t;assert(v<ONE);
        }
        H bound=pa[0]+2*pa[1]+3*pa[2];
        assert(bound<=ONE && ONE-bound<6);
    }
    void pulse(){
        prob[0]=ONE;
        int delta[6][4];
        for(int j=0;j<6;j++){
            int p=j%3,q=(j+(j<3?1:2))%3;
            delta[j][0]=p==0;delta[j][1]=q==0;
            delta[j][2]=p==1;delta[j][3]=q==1;
        }
        // In-place reverse order works because any 3x3 permutation adds
        // at least one unit in the 2x2 northwest subtable.
        for(int s=0;s<n;s++){
            H wt[6];
            for(int j=0;j<6;j++)wt[j]=pa[j>=3?2:(s%3!=j)];
            for(int a=s;a>=0;a--)for(int b=s-a;b>=0;b--)
            for(int c=s-a;c>=0;c--)for(int d=s-max(b,c);d>=max(0,s-a-b-c);d--){
                int i=index(a,b,c,d);H v=prob[i];if(!v)continue;
                prob[i]=0;
                for(int j=0;j<6;j++){
                    const int* h=delta[j];
                    int e=index(a+h[0],b+h[1],c+h[2],d+h[3]);
                    assert(i<e);prob[e]+=mul(v,wt[j]);
                }
            }
        }
    }
    void transform(const string& name){
        ofstream out(name,ios::binary);assert(out);
        vector<Big> prev(w*w),curr(w*w),next(w*w);
        vector<int> list;
        struct Jump{int src,self;int count[6];};
        vector<Jump> jumps;
        int offset[]={1-w,-w,w-1,-1,w,1};
        int count=0;
        for(int a=0;3*a<=n;a++)for(int b=a;a+2*b<=n;b++){
            int m[]={n-a,n-b,a+b};
            list.clear();jumps.clear();
            Big mass{};
            for(int c=0;c<=m[0];c++)for(int d=max(0,n-m[2]-c);d<=min(m[1],n-c);d++){
                int u=(c+1)*w+d+1;
                int t[]={c,d,n-c-d};
                list.push_back(u);prev[u]=curr[u]=Big{};
                curr[u].set(prob[index(a,b,c,d)]);mass.acc(curr[u],1);
                Jump x{};x.src=u;int p=0;
                for(int i=0;i<3;i++)for(int j=0;j<3;j++){
                    int f=t[i]*(m[j]-t[j]);
                    if(i==j)x.self+=f;
                    else x.count[p++]=f;
                }
                jumps.push_back(x);
            }
            for(int j=0;j<n/2;j++){
                for(int u:list)next[u]=Big{};
                for(const auto& x:jumps){
                    const Big& v=curr[x.src];
                    next[x.src].acc(v,x.self);
                    for(int h=0;h<6;h++)if(x.count[h])next[x.src+offset[h]].acc(v,x.count[h]);
                }
                Big total{};
                for(int u:list){
                    Big& t=next[u];
                    t.sub(curr[u],2*j*(n-j));t.sub(prev[u],(n-j+1)*(n-j+1));
                    t.divide((j+1)*(j+1));
                    total.acc(t,1);
                }
                Big want{};want.acc(mass,(n-j)*(n-j));want.divide((j+1)*(j+1));assert(want==total);
                mass=total;
                prev.swap(curr);curr.swap(next);
            }
            for(int u:list){out.write((char*)curr[u].x,sizeof(Big));++count;}
        }
        out.close();assert(out);
        cout<<count<<"\n";
    }
};
int main(int argc,char** argv){
    assert(argc==4 || argc==5);
    int n=stoi(argv[1]);ifstream in(argv[2]);assert(in);
    Work r(n,in);
    if(argc==4) r.pulse();
    else {
        assert(n==6 && string(argv[4])=="uniform");
        // Multiplicity factorial(6)^6 / prod_{ij} factorial(K_ij).
        const U f[]={1,1,2,6,24,120,720};
        for(int a=0;a<=n;a++)for(int b=0;b<=n-a;b++)
        for(int c=0;c<=n-a;c++)for(int d=max(0,n-a-b-c);d<=n-max(b,c);d++){
            H k=1;for(int i=0;i<6;i++)k*=f[n];
            for(int u:{a,b,n-a-b,c,d,n-c-d,n-a-c,n-b-d,a+b+c+d-n}){
                assert(k%f[u]==0);k/=f[u];
            }
            r.prob[r.index(a,b,c,d)]=k;
        }
    }
    r.transform(argv[3]);
}

