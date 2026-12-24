// T39c,d. Read a pre-generated input list. Write the four free counts per trial.
// ARM macOS target, little-endian int32. Full cell reconstruction checked per case.
#include <array>
#include <algorithm>
#include <cmath>
#include <vector>
#include <iostream>
#include <string>
#include <cstdint>
#include <random>
#include <cassert>
using namespace std;
using rng=mt19937_64;
inline double unif(rng&g){return (g()>>11)*0x1.0p-53;}
struct Grid{
    int n,l,N,epoch=0;
    double x,theta,d;
    bool torus,up,share;
    vector<int> last;
    vector<uint8_t> c,at;
    int K[9];
    Grid(int a,int b,double f,double t,string h):
        n(a),l(b),N(3*n),x(f),theta(t),d(-expm1(-3*x)),
        torus(h=="torus"||h=="up"),up(h=="up"),share(h=="share"),last(N),c(N),at(N){
            for(int i=0;i<N;++i)c[i]=torus?(i/l+l-i%l)%3:i%3;
            if(torus)assert(l*l==N&&l%3==0);
    }
    inline int take(int i){
        int z=last[i]==epoch?at[i]:c[i];
        --K[3*c[i]+z];
        return z;
    }
    inline void put(int i,int col){
        last[i]=epoch;at[i]=col;
        ++K[3*c[i]+col];
    }
    inline void flip(int a,int b){
        int p=take(a),q=take(b);
        put(b,p);put(a,q);
    }
    void path(rng&g){
        // The aggregate rate is sum x_f (2+theta).
        int m=poisson_distribution<int>(n*x*(2+theta))(g);
        const double cut=3*theta/(2+theta);
        for(int t=0;t<m;++t){
            int a,b,c;
            if(torus){
                int i=int(N*unif(g));
                int yp=(i%l==l-1)?1-l:1;
                int xp=i>=N-l?l-N:l;
                b=i+xp;c=i+yp;
                a=(up||g()&1)?i:i+xp+yp;
            }else{
                a=int(n*unif(g))*3;
                b=a+1;c=a+2;
                if(share)a-=a%6;
            }
            if(unif(g)<cut){
                switch(int(3*unif(g))){
                    case 0:flip(a,b);break;
                    case 1:flip(b,c);break;
                    default:flip(c,a);
                }
            }else{
                if(g()&1)swap(b,c);
                int p=take(a),q=take(b),r=take(c);
                put(a,r);put(b,p);put(c,q);
            }
        }
    }
    void cheaters(rng&g,bool rev){
        int m=int(round(2*n*d/3));
        int D=min(n,4*m+(int)ceil(10*log(n)));
        const double p=.5-pow(double(n),-4.);
        for(int j=1;j<=2;++j)for(int a=0;a<m;++a)
            for(int b=0;b<D;++b)if(unif(g)<p)
                flip(3*(rev?(m-1-a):a),3*(rev?(D-1-b):b)+(rev?3-j:j));
    }
    void run(rng&g,const string&h){
        ++epoch;
        for(int i=0;i<9;i++)K[i]=i%4==0?n:0;
        if(h=="torus"||h=="up"||h=="triple"||h=="share")path(g);
        else if(h=="pair"){
            // One independent swap pulse on the first two legs of each tile.
            double p=-.5*expm1(-2*x);
            for(int i=0;i<N;i+=3)if(unif(g)<p)flip(i,i+1);
        }else if(h=="idle"){
            for(int i=0;i<N;i+=3)if(unif(g)<d){
                flip(i+2,i+int(unif(g)*3));flip(i+1,i+int(unif(g)*2));
            }
        }else if(h=="shuffle"){
            for(int i=N-1;i>0;--i)flip(i,int((i+1)*unif(g)));
        }else if(h=="directed"||h=="palindrome"){
            if(h=="palindrome")cheaters(g,true);
            cheaters(g,false);
        }else assert(false);
        for(int i=0;i<3;++i){
            assert(K[3*i]+K[3*i+1]+K[3*i+2]==n);
            assert(K[i]+K[i+3]+K[i+6]==n);
        }
        assert(*min_element(K,K+9)>=0);
        if(epoch<=4){
            int h[9]={};
            for(int i=0;i<N;++i)++h[3*c[i]+(last[i]==epoch?at[i]:c[i])];
            for(int i=0;i<9;++i)assert(h[i]==K[i]);
        }
        int32_t z[4]={K[0],K[1],K[3],K[4]};
        cout.write((char*)z,sizeof z);
    }
};
int main(){
    ios_base::sync_with_stdio(false);
    int count;cin>>count;
    for(int i=0;i<count;++i){
        int id,n,l,T;double x,theta;string h;
        cin>>id>>h>>n>>l>>x>>theta>>T;
        assert(id==i&&T>0&&T%32==0);
        Grid a(n,l,x,theta,h);
        for(int b=0;b<32;b++){
            uint64_t seed;cin>>seed;assert(cin);
            rng g(seed);
            for(int q=0;q<T/32;++q)a.run(g,h);
        }
        cerr<<id<<" "<<h<<" "<<T<<"\n";
    }
    assert(cout.good());
}
