// First choose each element of {0,1,...,n-1} independently with probability k/n, implemented with geometric skips
// so that it's fast if k/n is small. This will end up with a sample of size k'. Adjust this to exactly k samples:
// if k'<k: sample k-k' from n-k' elements, then meld them into the original k' sample like a zipper
// if k'>k: sample k'-k from the existing k' and copy the k' down to k by missing out these k'-k elements

#include <cstdint>
#include <cmath>
#include <vector>
#include <algorithm>
#include "randbelow.h"
#include "exponential.hpp"
#include "various_sorts.hpp"

using u32 = std::uint32_t;
using u64 = std::uint64_t;

#ifndef SMALL
#define SMALL 16
#endif
namespace {

// d sorted distinct numbers below N, by insertion (for small d)
void small_sample(u32 N, u32 d, u32* out) {
    for (u32 i = 0; i < d; i++) {
        u32 r = randbelow(N - i), j;
        for (j = 0; j < i && r >= out[j]; j++) r++;
        for (; j < i; j++) std::swap(out[j], r);
        out[i] = r;
    }
}

// On entry 0<=k<=n<2^32 (hard limits), k<=n/2 (soft limit for efficiency)
void sample(u32 n, u32 k, u32* result) {
    if (k < SMALL) return small_sample(n, k, result);
    const u32 xcap = u32(4*std::sqrt(double(k))) + 8;       // room for surplus hits
    std::vector<u32> scratch(xcap);
    u32* extra = scratch.data();
    const double inv_lambda = k<n ? -1.0/std::log1p(-double(k)/n) : 0;
    u32 cnt, xcnt;
    while(1) {
        u64 pos = u64(exponential_dist::randexp()*inv_lambda);
        cnt = xcnt = 0;
        while (pos < n && cnt < k)     { result[cnt++] = u32(pos); pos += 1 + u64(exponential_dist::randexp()*inv_lambda); }
        while (pos < n && xcnt < xcap) { extra[xcnt++] = u32(pos); pos += 1 + u64(exponential_dist::randexp()*inv_lambda); }
        if (pos >= n) break;                                // retry only if the surplus overflows xcap (rare: about 4 sigma)
    }
    if (cnt < k) {
        // Too few: choose d ranks among the n-cnt unused values, convert to values while merging from the back.
        const u32 d = k - cnt;
        u32* rank = extra;                                  // extra is unused in this case
        if (d > xcap) return sample(n, k, result);          // a shortfall this large is as rare as the overflow
        sample(n - cnt, d, rank);
        u32 i = cnt, w = k;
        for (u32 j = d; j-- > 0;) {                         // j = d-1, ..., 0
            const u32 r = rank[j];
            while (i > 0 && result[i-1] - (i-1) > r) { result[--w] = result[i-1]; --i; }
            result[--w] = r + i;
        }
    } else if (xcnt > 0) {
        // Too many: choose xcnt sorted indices of the k+xcnt hits to delete, then move the blocks between them.
        const u32 total = k + xcnt;
        std::vector<u32> del(xcnt);
        sample(total, xcnt, del.data());
        u32 w = del[0];
        for (u32 j = 0; j < xcnt; j++) {
            const u32 lo = del[j] + 1, hi = j + 1 < xcnt ? del[j+1] : total;   // keep [lo, hi)
            const u32 lo0 = std::min(lo, k), hi0 = std::min(hi, k);            // part in result[]
            const u32 lo1 = std::max(lo, k), hi1 = std::max(hi, k);            // part in extra[]
            w = u32(std::copy(result + lo0, result + hi0, result + w) - result);
            w = u32(std::copy(extra + (lo1 - k), extra + (hi1 - k), result + w) - result);
        }
    }
}
} // namespace

extern "C" void sorted_indfix(u32 n, u32 k, u32* result) {
  if (k > n/2) {
    sample(n, n-k, result);
    various_sorts::complement(result, k, n-k);
  }else{
    sample(n, k, result);
  }
}

extern "C" void random_indfix(u32 n, u32 k, u32* result) {
    sorted_indfix(n, k, result);
    for (u32 i = 0; i < k; i++) {
        u32 r = randbelow(i + 1);
        auto t = result[i];
        result[i] = result[r];
        result[r] = t;
    }
}
