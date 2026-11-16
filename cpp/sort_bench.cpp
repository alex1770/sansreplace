// Two-level vs one-level bucket sorting and pdqsort on Cardchoose Pólya inputs.
// g++ -O3 -march=native -std=c++17 cardchoose_twolevel_bench.cpp -o twolevelbench
// ./twolevelbench N K [mintime=1.23456]
#include "various_sorts.hpp"
#include <boost/sort/pdqsort/pdqsort.hpp>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>
using u32 = std::uint32_t;
using Clock = std::chrono::steady_clock;

static void polya(u32 N, u32 K, u32* a) {
    std::mt19937_64 rng(0x91a7c3d42fbe0015ULL);
    const u32 m = N-K+1;
    for (u32 i=0; i<K; ++i) {
        std::uniform_int_distribution<u32> dist(0, m+i-1);
        u32 r = dist(rng);
        a[i] = r<m ? r : a[r-m];
    }
}

template <class Func>
static void run(const char* name, Func&& fn,
                const std::vector<u32>& original,
                const std::vector<u32>& expected,
                std::vector<u32>& work,
                double mintime) {
    double totns=0, tottime=0;
    int64_t trials=0;
    do{
        std::copy(original.begin(), original.end(), work.begin());
        auto t0 = Clock::now();
        fn(work.data());
        auto t1 = Clock::now();
        double dt = std::chrono::duration<double,std::nano>(t1-t0).count();
        tottime+=dt;
        double ns = dt/original.size();
        if (expected.size()>0 && work != expected) {std::cerr << "FAILED: " << name << "\n"; std::exit(1);}
        totns+=ns;
        trials++;
    }while(tottime<mintime*1e9);
    printf("%-14s   mean %6.2f ns/K      num %8ld\n",name,totns/trials,trials);
}

int main(int argc,char** argv) {
    if (argc<3 || argc>4) {std::cerr << "Usage: " << argv[0] << " N K [trials]\n";return 1;}
    const u32 N=std::stoul(argv[1]), K=std::stoul(argv[2]);
    const double mintime=argc==4 ? std::stof(argv[3]) : 0.5;
    bool check=false;
    if (K<1 || K>N) return 1;
    const u32 m=N-K+1;
    std::cout << "N="<<N<<" K="<<K<<" m="<<m<<" mintime="<<mintime<<"\n";
    std::vector<u32> original(K), expected, work(K);
    printf("Generating data to be sorted\n");
    polya(N,K,original.data());
    printf("Starting tests\n");
    run("pdqsort",[&](u32* a){boost::sort::pdqsort(a,a+K);},original,expected,work,mintime);
    expected=work;
    if(K<=100000000)run("one-level",[&](u32* a){various_sorts::bucket_sort(a,K,m);},original,expected,work,mintime);
    if(m<K)run("counting",[&](u32* a){various_sorts::counting_sort(a,K,m);},original,expected,work,mintime);
    for (u32 l2b: {24, 25, 26})// {12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23})
        run((std::string("two-")+std::to_string(l2b)).c_str(),
            [&](u32* a){various_sorts::two_layer_bucket_sort(a,K,m,l2b);},
            original,expected,work,mintime);
}
