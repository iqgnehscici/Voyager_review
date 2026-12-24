// T41. Exact event simulation in continuous model time. Same permutation, three codes.
#include <cassert>
#include <iostream>
#include <random>
#include <array>
#include <vector>
#include <cstdint>
#include <algorithm>
using namespace std;
using Engine=mt19937_64;
double coin(Engine& g){return (g()>>11)*0x1.0p-53;}
int mod3(int i){return ((i%3)+3)%3;}
struct Trial{
    int l,n,N,key=0;
    double x,theta,u;
    vector<int> origin,seen;
    vector<array<uint8_t,3>> code;
    int32_t k[3][9];
    Trial(int l_,double x_,double th,double a):
        l(l_),n(l*l/3),N(n*3),x(x_),theta(th),u(a),origin(N),seen(N),code(N){
        assert(l%3==0);
        int freq[3][3]={};
        for(int z=0;z<N;++z){
            int i=z/l,j=z%l;
            int c=mod3(i-j),h=1+(c==0);
            code[z][0]=c;code[z][1]=mod3(i+j-h);code[z][2]=mod3(-i-j-h);
            for(int a=0;a<3;++a)freq[a][code[z][a]]++;
        }
        for(auto& a:freq)for(auto q:a)assert(q==n);
    }
    int get(int i){return seen[i]==key?origin[i]:i;}
    void put(int i,int src){
        int old=get(i);
        for(int z=0;z<3;++z){
            int q=code[i][z]*3;
            --k[z][q+code[old][z]];++k[z][q+code[src][z]];
        }
        seen[i]=key;origin[i]=src;
    }
    void shot(Engine& g){
        ++key;
        for(auto& z:k)for(int j=0;j<9;++j)z[j]=(j%4==0?n:0);
        int r=poisson_distribution<int>(n*x*(2+theta))(g);
        const double swap_prob=3*theta/(2+theta);
        for(int j=0;j<r;j++){
            int o=int(N*coin(g)),di=(o>=N-l?l-N:l),dj=(o%l==l-1?1-l:1);
            int a=(coin(g)<.5*(1+u)?o:o+di+dj),b=o+di,c=o+dj;
            if(coin(g)<swap_prob){
                int q=int(coin(g)*3);
                if(q==1)a=c;else if(q==2)b=c;
                int s=get(a);put(a,get(b));put(b,s);
            }else{
                if(g()&1)swap(b,c);
                int s=get(a);put(a,get(c));put(c,get(b));put(b,s);
            }
        }
        for(auto& z:k){
            for(int a=0;a<3;++a){
                assert(z[3*a]+z[3*a+1]+z[3*a+2]==n);
                assert(z[a]+z[a+3]+z[a+6]==n);
            }
            assert(*min_element(z,z+9)>=0);
        }
        if(key<=2){
            int q[3][9]={};vector<int> a(N);
            for(int s=0;s<N;++s){
                int src=get(s);assert(a[src]++==0);
                for(int z=0;z<3;++z)++q[z][3*code[s][z]+code[src][z]];
            }
            for(int r=0;r<3;r++)for(int j=0;j<9;j++)assert(q[r][j]==k[r][j]);
        }
        int32_t t[12];
        for(int a=0;a<3;++a){
            for(int z=0;z<4;++z)t[4*a+z]=k[a][z+z/2];
        }
        cout.write((char*)t,sizeof t);
    }
};
int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    int cases;cin>>cases;
    for(int id=0;id<cases;id++){
        int j,l,T;double x,theta,u;
        cin>>j>>l>>x>>theta>>u>>T;
        assert(j==id&&T%64==0&&T>0);
        Trial s(l,x,theta,u);
        for(int a=0;a<64;a++){
            uint64_t seed;cin>>seed;assert(cin);
            Engine g(seed);
            for(int b=0;b<T/64;++b)s.shot(g);
        }
        cerr<<j<<" "<<l<<" "<<T<<"\n";
    }
    assert(cout.good());
}
