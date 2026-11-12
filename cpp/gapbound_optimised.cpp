#include <stdint.h>
#include <cstdio>
#include <cstdint>

#include <cmath>
#include <algorithm>

#include "randbelow.h"
#include "exponential.hpp"

// Find gaps by using tight bounds on the CDF of the gap distribution
//
// Let's say we want to choose k elements from {0,1,...,n-1}.
// P(Smallest of these k elements >= j) = C(n-j,k)/C(n,k)
// The key pair of inequalities are
//        (1-j/n)(1-j/m) <= (1-j/(n-i))(1-j/(m+i)) <= (1-j/s)^2,
// where 1<=k<=n, m=n-(k-1), 0<=i<k, 0<=j<=n-k, s=(m+n)/2.
// Multiplying these inequalities over i=0,...,k-1 and taking the square root gives
// ((1-j/n)(1-j/m))^(k/2) <= (n-j)!(n-k)!/(n!(n-j-k)!) = C(n-j,k)/C(n,k) <= (1-j/s)^k
// The middle term is the probability that the gap to the first chosen element is at least j.
// (Note that it's symmetric in j and k.)
//
// Given a uniformly distributed U in [0,1], we want to find the biggest j, call it j*, such that C(n-j,k)/C(n,k) > U.
// The upper bound on C(n-j,k)/C(n,k) is easily invertible in j, so j_high = [s*(1-U^(1/k))] is an upper bound on j*.
// If j=j_high satisfies (1-j/n)(1-j/m) > U^(2/k) then C(n-j,k)/C(n,k) > U, so j_high=j* and we've found the correct gap for this U.
// If not (and this is quite rare in the cases that matter) then we fallback to working out the exact value of C(n-j,k)/C(n,k)
// and we step down one-by-one from j_high until we find j such that C(n-j,k)/C(n,k)>=U, and that will be our desired j*.
//
// The subroutine that works out C(n-j,k)/C(n,k) takes min(j,k) time units, and since jk~=n, it may seem that this introduces
// a time proportional to sqrt(n) in one of our steps (of which there are k). But happily this actually ends up taking
// amortised O(1) time, averaged over the k steps of the main loop, so the overall algorithm is still O(k). This is because
// the gap between the bounds is very tight when min(j,k) is large, so it is very rarely necessary to calculate
// C(n-j,k)/C(n,k) in these difficult cases. See comments in R() for details.

// Return (n-j choose k) / (n choose k)   (symmetric in j and k)
// which is the probability that the smallest of k choices from {0,1,...,n-1} is at least j
static inline double R(uint32_t j, uint32_t n, uint32_t k){
  if(uint64_t(j)+k>n)return 0;
  uint32_t a=std::min(j,k);
  uint32_t b=std::max(j,k);
  /*
    // Let N,K be the original values of n,k ( on entry to gapbound_optimised()).
    // During the run of the program, k will decrease in steps of 1 from K to 1, and
    // n will decrease in steps of roughly N/K, leaving k/n roughly constant at K/N.
    // 
    // We are not doing this commented out direct evaluation using lgamma because
    //
    // (a) there is a danger of significant cancellation error if n is large, and
    //
    // (b) it's not necessary to do it to keep the algorithm O(K) overall, because
    //     the probability of calling R() at iteration k (k=K,K-1,...,1) is approx k/(4n) ~= K/(4N),
    //     and the work done by the simple (not using lgamma) version of R() is about
    //     min(k,n/k) ~= min(k,N/K) units (a unit being a few simple floating point operations).
    //
    //     A slightly more accurate estimate, accounting for the distribution of j conditioned
    //     on visiting R(), gives approximately K^3/(8N) iterations of R()'s inner loop when
    //     K^2 << N, rising to at most about K/2 when K^2 >> N (assuming K << N).
    //
    //     Thus R() doesn't spoil the O(K) running time, and its practical contribution is
    //     modest: on average, at most about half an inner-loop iteration per K.
    //
    if(a>1000){
      return std::exp(lgamma(n-j+1.) - lgamma(n-j-k+1.) + lgamma(n-k+1.) - lgamma(n+1.));
    }
  */
  double r=1.;
  for(uint32_t i=0;i<a;i++)r*=1.-double(b)/(n-i);
  return r;
}

static inline void gapbound_optimised(uint32_t n, uint32_t k, uint32_t* result) {
  uint32_t p=0;

  if(k>n/2){
    // If dense then do it by stepping over all n
    // This ensures k/n is bounded in the main method, which is necessary to make it work
    
    while(k>0){
      double U=randdouble();
      uint32_t j=0;
      double r=1.;
      while(1){
        r*=1-k/double(n-j);
        if(r<=U)break;
        j++;
      }
      *(result++)=p+j;
      p+=j+1;
      k--;
      n-=j+1;
    }
    
  }else{
    uint32_t k1=171, k2=2602, k3=5861719;
    if(k>=1000){
      double eps = 1e-3, outlier=4;
      double x = double(n)/eps;
      k1 = std::ceil(outlier*std::pow(x/720, 1/6.));
      k2 = std::ceil(outlier*sqrt(sqrt(x/24)));
      k3 = std::ceil(outlier*sqrt(x/2));
    }
    while(k>=10){
      // Find j = min of k distinct random things in [0,...,n-1)
      double t=exponential_dist::randexp()/k;// Positive and usually small

      double dlo,dhi;

      // 1-exp(-t) = t - t^2/2! + t^3/3! - t^4/4! + t^5/5! - ...
      // We'd prefer not to do an exp() if we can avoid it
      // It helps the branch predictor to gate it on k rather than t, even if t is the better predictor of how well the bounds work
      if(k>=k3){
        dhi = t;
        dlo = dhi - 1/2.*t*t;
      }else if(k>=k2){
        dhi = t*(1 - t*(1/2. - t*1/6.));
        double t2 = t*t;
        dlo = dhi - 1/24.*t2*t2;
      }else if(k>=k1){
        dhi = t*(1 - t*(1/2. - t*(1/6. - t*(1/24. - 1/120.*t))));
        double t2 = t*t;
        dlo = dhi - 1/720.*t2*t2*t2;
      }else{
        dlo=dhi=1-exp(-t);
      }
      
      double vhigh=1-dlo;// vhigh >= U^(1/k)
      uint32_t m=n-k+1;
      double dj=0.5*(double(m)+n)*dhi;// Use doubles to avoid possible overflow in m+n or in conversion to j
      uint32_t j;
      if(dj>=n-k)j=n-k; else j=dj;
      
      if((1-(double)j/n)*(1-(double)j/m)<vhigh*vhigh){
        double R1=R(j,n,k);
        double U=std::exp(-(k*t));
        while(R1<U){
          j--;
          R1*=(n-j)/double(n-j-k);
        }
      }

      *(result++)=p+j;
      p+=j+1;
      k--;
      n-=j+1;
    }// k
    
    // Quadratic insertion method for small k
    {
      uint32_t i,j;
      for(i=0;i<k;i++){
        uint32_t r=p+randbelow(n--);
        for(j=0;j<i&&r>=result[j];j++)r++;
        for(;j<i;j++){uint32_t t=result[j];result[j]=r;r=t;}
        result[i]=r;
      }
    }
    
  }
}

extern "C" void sorted_gapbound_optimised(uint32_t n, uint32_t k, uint32_t* result) {
    gapbound_optimised(n, k, result);
}

extern "C" void random_gapbound_optimised(uint32_t n, uint32_t k, uint32_t* result) {
    gapbound_optimised(n, k, result);
    for (uint32_t i = 0; i < k; i++) {
        uint32_t r = randbelow(i + 1);
        auto t = result[i];
        result[i] = result[r];
        result[r] = t;
    }
}
