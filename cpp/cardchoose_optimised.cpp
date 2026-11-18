/*
 * Copyright 2018 Google LLC
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     https://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

#include <stdint.h>

#include <algorithm>

#include "randbelow.h"
#include "various_sorts.hpp"

static inline void cardchoose_optimised(uint32_t n, uint32_t k, uint32_t* result) {
    if(k==0)return; // Prevents awkward wrapping case where k=0, n=2^32-1, t=2^32=0
    auto t = n - k + 1;
    for (uint32_t i = 0; i < k; i++) {
      uint32_t r = randbelow(t + i);
        if (r < t) {
            result[i] = r;
        } else {
            result[i] = result[r - t];
        }
    }
    various_sorts::sort(result, k, t);
}

extern "C" void sorted_cardchoose_optimised(uint32_t n, uint32_t k, uint32_t* result) {
    if(k==0)return; // Prevents awkward wrapping case where k=0, n=2^32-1, t=2^32=0
    bool complement=(k > n/2);
    if (complement) k = n-k;
    cardchoose_optimised(n, k, result);
    for (uint32_t i = 0; i < k; i++) {
        result[i] += i;
    }
    if (complement) various_sorts::complement(result, n-k, k);
}

extern "C" void random_cardchoose_optimised(uint32_t n, uint32_t k, uint32_t* result) {
    // Writing out the complement and non-complement possibilities in full, rather than factorising, to preserve
    // the optimisation of folding result[i]+=i in with the random permutation.
    if (k > n/2) {
        cardchoose_optimised(n, n-k, result);
        for (uint32_t i = 0; i < n-k; i++) result[i]+=i;
        various_sorts::complement(result, k, n-k);
        for (uint32_t i = 0; i < k; i++) {
            uint32_t r = randbelow(i + 1);
            auto t = result[i];
            result[i] = result[r];
            result[r] = t;
        }
    } else {
        cardchoose_optimised(n, k, result);
        for (uint32_t i = 0; i < k; i++) {
            uint32_t r = randbelow(i + 1);
            auto t = result[i] + i;
            result[i] = result[r];
            result[r] = t;
        }
    }
}
