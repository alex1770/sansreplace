// Marsaglia-Tsang ziggurat generator for Exp(1).
// Requires random64() and randdouble() from randbelow.h.

#pragma once

#include <algorithm>
#include <cstdint>
#include <cstddef>
#include <vector>

namespace exponential_dist {
    
    struct ZigExpTable {
        static constexpr double R = 7.69711747013104972;
        static constexpr double V = 0.0039496598225815571993;
      
        uint64_t ke[256];
        double we[256], fe[256];
    
        ZigExpTable() {
            constexpr double M = 9007199254740992.0; // 2^53
    
            double d = R, previous = d;
            double q = V / std::exp(-d);
    
            ke[0] = uint64_t((d/q)*M);
            ke[1] = 0;
    
            we[0] = q/M;
            we[255] = d/M;
    
            fe[0] = 1.;
            fe[255] = std::exp(-d);
    
            for (int i=254; i>=1; --i) {
                d = -std::log(V/d + std::exp(-d));
    
                ke[i+1] = uint64_t((d/previous)*M);
                previous = d;
    
                we[i] = d/M;
                fe[i] = std::exp(-d);
            }
        }
    };
    
    static inline double randexp() {
        static const ZigExpTable z;
    
        while (true) {
            uint64_t bits = random64() >> 11; // 53 random bits
            unsigned i = bits & 255;
    
            double x = bits*z.we[i];
    
            // Fast acceptance: approximately 99% of draws.
            if (bits < z.ke[i]) return x;
    
            // Exponential tail.
            if (i == 0) return ZigExpTable::R - std::log(1-randdouble());// randdouble() is guaranteed < 1
    
            // Rejection test for the remaining strip.
            if (z.fe[i] + randdouble()*(z.fe[i-1]-z.fe[i]) < std::exp(-x)) return x;
        }
    }
  
}    
