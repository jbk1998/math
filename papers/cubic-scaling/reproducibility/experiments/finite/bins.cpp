#include <cstdint>
// Input is a little-endian 64-bit word per arc. Use its lowest 56 bits.
extern "C" void bins(const uint64_t* in, int64_t* out, int n) {
    for (int i=0; i<n; ++i) {
        uint64_t u = in[i] & ((UINT64_C(1)<<56)-1);
        if(u >= (UINT64_C(1)<<52)){out[i]=INT64_C(1)<<38;continue;}
        uint64_t q=u, t=0;
        for (unsigned k=1;k<=12;k++) {
            t+=q/k;
            q=(uint64_t)(((__uint128_t)q*u)>>56);
        }
        out[i]=(t>>14) ? t>>14 : 1;
    }
}
