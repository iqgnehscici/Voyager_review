// Integer dense 1D histogram squaring with a common probability denominator.
// If the input mass is at most M=2^60, every unrounded coefficient is <=M^2.
#include <vector>
#include <cstdint>
#include <cassert>
using I=uint64_t;
using W=__uint128_t;
extern "C" void square_hist(int n,const I* src,I* dst){
    constexpr I M=I(1)<<60;
    W sum=0; for(int i=0;i<n;++i)sum+=src[i];assert(sum<=M);
    std::vector<W> s(2*n-1);
    for(int i=0;i<n;i++)if(src[i]){
        const I a=src[i];
        s[i+i]+=W(a)*a;
        const I b=a*2;
        for(int j=0;j<i;j++)s[i+j]+=W(b)*src[j];
    }
    for(int i=0;i<2*n-1;++i)dst[i]=I(s[i]>>60);
}

