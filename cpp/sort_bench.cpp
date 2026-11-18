// Two-level vs one-level bucket sorting vs counting sort vs pdqsort on Cardchoose Pólya inputs.
// g++ -O3 -march=native -std=c++17 cpp/sort_bench.cpp -o twolevelbench
// ./twolevelbench N K [mintime=1.23456]
#include "various_sorts.hpp"
#include <boost/sort/pdqsort/pdqsort.hpp>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>
using std::vector;
using u32 = std::uint32_t;
using u64 = std::uint64_t;
using Clock = std::chrono::steady_clock;
std::mt19937_64 rng(0x91a7c3d42fbe0015ULL);

static void polya(u32 N, u32 K, u32* a) {
    const u32 t = N-K+1;
    for (u32 i=0; i<K; ++i) {
        std::uniform_int_distribution<u32> dist(0, t+i-1);
        u32 r = dist(rng);
        a[i] = r<t ? r : a[r-t];
    }
}

static inline u64 mix64(u64 z) {        // SplitMix64 finaliser
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static u64 seq_hash(u64 h, const vector<u32> &a) {
    for (u32 v:a) h = mix64(h + v);   // order matters
    return h;
}

template <class Func>
static u64 run(const char* name, Func&& fn,
                const vector<vector<u32>>& pool, // M lots of K-vectors
                u64 expected, // 42 is a special value meaning "unset"
                double mintime) {
    double totns=0, tottime=0;
    int64_t trials=0;
    const u32 K=pool[0].size(),M=pool.size();
    u64 calcexpected=1;
    vector<u32> work(K);
    do{
      u32 i=trials%M;
        std::copy(pool[i].begin(), pool[i].end(), work.begin());
        auto t0 = Clock::now();
        fn(work.data());
        auto t1 = Clock::now();
        double dt = std::chrono::duration<double,std::nano>(t1-t0).count();
        tottime+=dt;
        double ns = dt/K;
        if(trials<M)calcexpected=seq_hash(calcexpected, work);
        totns+=ns;
        trials++;
        if(trials==M && expected!=42 && expected!=calcexpected) {std::cerr << "FAILED: " << name << "\n"; std::exit(1);}
    }while(trials<M || tottime<mintime*1e9);
    printf("%-14s   mean %6.2f ns/K      num %8ld\n",name,totns/trials,trials);
    return calcexpected;
}

int main(int argc,char** argv) {
    if (argc<3 || argc>4) {std::cerr << "Usage: " << argv[0] << " N K [mintime]\n";return 1;}
    const u32 N=std::stoul(argv[1]), K=std::stoul(argv[2]);
    const double mintime=argc==4 ? std::stof(argv[3]) : 0.5;
    if (K<1 || K>N) {fprintf(stderr,"K out of range\n");return 1;}
    const u32 t=N-K+1;
    std::cout << "N="<<N<<" K="<<K<<" t="<<t<<" mintime="<<mintime<<"\n";
    
    printf("Generating data to be sorted\n");
    const u32 M = std::clamp<u32>((1u << 22) / K, 1, 1u << 16);
    vector<vector<u32>> pool(M, vector<u32>(K));
    for (u32 j = 0; j < M; ++j) polya(N, K, pool[j].data());
    
    printf("Starting tests\n");
    u64 expected=run("pdqsort",[&](u32* a){boost::sort::pdqsort(a,a+K);},pool,42,mintime);
    if(K<=100000000)run("one-level",[&](u32* a){various_sorts::bucket_sort(a,K,t);},pool,expected,mintime);
    //for (double llbf: {0.1, 0.2, 0.3, 0.4, 0.6, 0.8, 1.0, 1.2})// {24, 25, 26})// {12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23})
    //run((std::string("one-")+std::to_string(llbf)).c_str(),[&](u32* a){various_sorts::bucket_sort(a,K,t,llbf);},pool,expected,mintime);
    if(t<16*u64(K))run("counting",[&](u32* a){various_sorts::counting_sort(a,K,t);},pool,expected,mintime);
    //for (double llbf: {0.4, 0.6, 0.8, 1.0, 1.2})// {24, 25, 26})// {12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23})
    //  run((std::string("two-")+std::to_string(llbf)).c_str(),
    run("two-level",[&](u32* a){various_sorts::two_layer_bucket_sort(a,K,t);},pool,expected,mintime);
}
