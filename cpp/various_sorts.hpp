#pragma once

#include <algorithm>
#include <cstdint>
#include <cstddef>
#include <cmath>
#include <vector>
#include <boost/sort/pdqsort/pdqsort.hpp>

// A counting sort and two bucket sort functions to sort k integers that are in the range [0,t).
//
// The bucket sorts work well when the distribution of entries is uniform and *sufficiently* independent.
// In particular the Pólya distribution for t>=k has the property that the probability of two elements
// sharing a bucket is O(1/B), where B, the number of buckets, is chosen to be proportional to k.

namespace various_sorts {

    using u32 = std::uint32_t;
    using u64 = std::uint64_t;
    
    // Compare-and-swap suitable for inlining into small sorting networks.
    static inline void cs(u32& x, u32& y) {
        u32 lo = std::min(x,y);
        y+= x-lo;
        x = lo;
    }

    // 2-, 3-, and 4-element sorting networks, falling back to insertion sort
    static inline void sort_tiny(u32* a, u32 begin, u32 end) {
        switch (end - begin) {
        case 0: case 1: break;
        case 2: {
            u32 x = a[begin], y = a[begin+1];
            cs(x, y); a[begin] = x; a[begin+1] = y;
            break;
        }
        case 3: {
            u32 x = a[begin], y = a[begin+1], z = a[begin+2];
            cs(x,y); cs(y,z); cs(x,y);
            a[begin] = x; a[begin+1] = y; a[begin+2] = z;
            break;
        }
        case 4: {
            u32 w = a[begin], x = a[begin+1], y = a[begin+2], z = a[begin+3];
            cs(w,x); cs(y,z); cs(w,y); cs(x,z); cs(x,y);
            a[begin] = w; a[begin+1] = x; a[begin+2] = y; a[begin+3] = z;
            break;
        }
        default:
            for (u32 j = begin+1; j < end; ++j) {
                u32 x = a[j], p = j;
                while (p > begin && a[p-1] > x) {
                    a[p] = a[p-1];
                    --p;
                }
                a[p] = x;
            }
        }
    }
  
    // Sort k integers, each in [0,t). This is appropriate if t is not too big (<=k say)
    inline void counting_sort(u32* a, u32 k, u32 t) {
        std::vector<u32> count(t, 0);
        for (u32 i = 0; i < k; ++i) ++count[a[i]];
        u32 p = 0;
        for (u32 x = 0; x < t; ++x) {
            std::fill_n(a + p, count[x], x);
            p += count[x];
        }
    }
    
    // Sort k integers, each in [0,t). Assumes t >= k.
    inline void bucket_sort(u32* a, u32 k, u32 t) {
        if (k < 2) return;
    
        const u32 B = std::ceil(0.4*k); // Approximately 0.4k buckets
        std::vector<u32> pos(B + 1, 0), tmp(k);
        const double scale = double(B) / t;

        // bucket() may not always match the "true" integer calculation u32(u64(x)*B/t), but
        // we don't care so long as it's monotonic and returns a value in [0,B).
        auto bucket = [&](u32 x) -> u32 { return u32(x*scale); };
    
        // Count, then convert counts into bucket starting offsets.
        for (u32 i = 0; i < k; ++i) ++pos[bucket(a[i]) + 1];
        for (u32 i = 1; i <= B; ++i) pos[i] += pos[i - 1];
    
        // Distribute into contiguous buckets. pos[i] becomes the end of bucket i.
        for (u32 i = 0; i < k; ++i) tmp[pos[bucket(a[i])]++] = a[i];
    
        u32 begin = 0;
        for (u32 i = 0; i < B; ++i) {
            u32 end = pos[i];
            sort_tiny(tmp.data(), begin, end);            
            begin = end;
        }
    
        std::copy(tmp.begin(), tmp.end(), a);
    }
    
    // Sort k values in [0,t) in two stages.
    // When k is large this is a big improvement compared with sorting all at once, because
    // it only has to sort relatively few items at a time, so the caching is much better.
    // At the top level partition into c coarse bins, by directly mapping value x into x>>l2b
    // then bucket sort each bin.
    // On entry assume t>=1, k+t<=2^32, a[0],...,a[k-1] are in [0,t).
    inline void two_layer_bucket_sort(u32* a, u32 k, u32 t) {
        if (k < 2) return;
        // Number of coarse buckets, c, goes like sqrt(k) to balance the cache pressure of the first scatter-write
        // which is proportional to c, with the cache pressure of the sorts of each bucket which is proportional to k/c
        u32 l2b=std::min(std::max(int(std::round(2.564+std::log2(double(t)/std::sqrt(k)))),0),31);
        u32 c = ((t-1)>>l2b)+1;// Number of coarse buckets
        
        std::vector<u32> tmp(k);
        std::vector<u32> coarse(c+1, 0);
    
        for (u32 i = 0; i < k; ++i) ++coarse[(a[i]>>l2b)+1];
        for (u32 i = 1; i <= c; ++i) coarse[i] += coarse[i-1];
        // Map a[]-value x to top level bin ci=x>>l2b, which is stored contiguously in
        // tmp[coarse[ci], ..., coarse[ci+1]-1] for coarse[] at this point in the code
        for (u32 i = 0; i < k; ++i) {
            const u32 x = a[i];
            tmp[coarse[u32(x>>l2b)]++] = x;
        }
    
        // The reusable counter array, pos, covers one coarse partition at a time.
        std::vector<u32> pos;
        for (u32 ci = 0; ci < c; ++ci) {
            const u32 start = ci > 0 ? coarse[ci-1] : 0;
            const u32 end = coarse[ci];
            const u32 len = end - start;
            if (len == 0) continue;
            if (len == 1) {
                a[start] = tmp[start];
                continue;
            }
            const u32 b = len - len/3; // number of lower level bins, approximately (2/3)len
            pos.assign(std::size_t(b)+1, 0); // Resize to b+1 elements and set them to 0
    
            // After writing out the values into tmp[], coarse[ci] is the _end_ of coarse bucket ci.
            // Values in this bucket satisfy (x>>l2b)=ci.
            // So tmp[start,...,end-1] will be a[]-values x satisfying this, which means
            // x is in [ci<<l2b, (ci+1)<<l2b)
            
            const u32 lo = u32(ci<<l2b);
            const auto index = [=](u32 x) -> u32 { return u32(((x-lo)*u64(b))>>l2b); };
    
            // Local counting distribution: tmp coarse partition -> a partition.
            for (u32 i = start; i < end; ++i) ++pos[index(tmp[i])+1];
            for (u32 j = 1; j <= b; ++j) pos[j] += pos[j-1];
            for (u32 i = start; i < end; ++i) {
                const u32 x = tmp[i];
                a[start + pos[index(x)]++] = x;
            }
    
            u32 begin = start;
            for (u32 j = 0; j < b; ++j) {
                const u32 stop = start + pos[j];
                sort_tiny(a, begin, stop);
                begin = stop;
            }
        }
    }
    
    // Input:
    //   0 <= m <= k
    //   a[] has space for k elements, of which the first m are defined:
    //   0 <= a[0] < a[1] < ... < a[m-1] < m+k < 2^32
    // Output:
    //   Sorted complement of {a[0], ..., a[m-1]}, i.e.,
    //   0 <= a[0] < a[1] < ... < a[k-1] < m+k
    //   where all new a[i]s are different from all old a[i]s.
    // This uses temporary spare memory up to half the size of the input array.
    inline void complement(u32* a, u32 k, u32 m) {
        const u32 n = m + k;
    
        // Scratch: one byte per value in [0, n); 1 = keep (not in input).
        std::vector<std::uint8_t> scratch(n,1);
        std::uint8_t* keep = scratch.data();
    
        for (u32 i = 0; i < m; i++) keep[a[i]] = 0;
    
        // Avoids mispredicted branches: always store v, keep overwriting until we increment when v is kept
        u32 out = 0;
        for (u32 v = 0; out < k; v++) {
            a[out] = v;
            out += keep[v];
        }
    }

    // On entry assume t>=1, k+t<=2^32, a[0],...,a[k-1] are in [0,t).
    inline void sort(u32* a, u32 k, u32 t) {
        if (k < 2 || t == 1) return;                     // nothing to sort
        // Counting sort wins while t <= f*k; f falls as the count array outgrows the caches.
        const double f = k < (1u << 21) ? 1.25
            : k < (1u << 23) ? 0.8
            : k < (1u << 27) ? 0.5
            :                  0.25;
        if (k >= 10 && t <= f*k) return counting_sort(a, k, t);
        if (k < 20)    return boost::sort::pdqsort(a, a + k);
        if (k < 12000) return bucket_sort(a, k, t);
        return two_layer_bucket_sort(a, k, t);
    }
    
} // namespace various_sorts
