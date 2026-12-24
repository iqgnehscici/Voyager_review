// T37. Upper DP uses Bernstein control distributions, lower DP a physical grid.
// Probabilities and values rounded in the specified direction to Q31.
// For each control vector u, the tail V(threshold) satisfies
// V_next(t) = max_u sum_s u(s) V(t-s), where s is the signed increment.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error "T37 requires assertions enabled."
#endif
using namespace std;
using U=uint32_t;
using H=uint64_t;
constexpr H ONE=H{1}<<31;
constexpr int w=27;
template<bool Up>void solve(int idx,ifstream& in){
    int B,L,p,sign;
    in>>B>>L>>p>>sign;
    assert(in && B>=3 && B<10000 && L>=1 && p>=1 && (sign==1||sign==-1));
    vector<vector<pair<int,U>>> pts(p);
    for(auto& row:pts){
        H mass=0;
        for(int s=-w;s<=w;++s){
            H x;in>>x;assert(in && x<=ONE);
            mass+=x;
            if(x)row.push_back({-s*sign,U(x)});
        }
        assert(Up?(mass>=ONE && mass<=ONE+55):(mass<=ONE && mass+55>=ONE));
    }
    vector<U> v(2*B+1+2*w),t(v.size()),line(2*B+1);
    U *a=v.data()+B+w,*b=t.data()+B+w;
    vector<H> tmp(2*B+1);
    for(int k=-B;k<=B;k++)a[k]=(k<=0?ONE:0);
    for(int j=1;j<=L;++j){
        fill(a-B-w,a-B,Up?ONE:a[-B]);
        fill(a+B+1,a+B+1+w,Up?a[B]:0);
        fill(b-B,b+B+1,0);
        for(const auto& row:pts){
            fill(tmp.begin(),tmp.end(),Up?ONE-1:0);
            for(auto [shift,r]:row){
                const U* z=a-B+shift;
                for(int i=0;i<=2*B;i++)tmp[i]+=H(z[i])*r;
            }
            for(int i=0;i<=2*B;i++)b[-B+i]=max(b[-B+i],U(min(ONE,tmp[i]>>31)));
        }
        swap(a,b);
        if(j<=3 || j==16 || j==64 || j==256 || j==L){
            int c=(45*j+271)/272;
            int x=sign==1?c:1-c;
            assert(-B<=x && x<=B);
            for(int i=-B+1;i<=B;i++)assert(a[i]<=a[i-1]);
            cout<<idx<<" "<<j<<" "<<a[x]<<" "<<a[-B]<<" "<<a[B]<<"\n";
        }
    }
}
int main(int argc,char**argv){
    assert(argc==2);ifstream f(argv[1]);int r;f>>r;assert(r>=1 && r<=20);
    for(int i=0;i<r;++i){int up;f>>up;if(up)solve<true>(i,f);else solve<false>(i,f);}
}

