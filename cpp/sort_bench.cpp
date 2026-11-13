// Two-level vs one-level bucket sorting and pdqsort on Cardchoose Pólya inputs.
// g++ -O3 -march=native -std=c++17 cardchoose_twolevel_bench.cpp -o twolevelbench
// ./twolevelbench N K [trials=2]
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
                int trials) {
    double best=1e100, total=0;
    for (int i=0; i<trials; ++i) {
        std::copy(original.begin(), original.end(), work.begin());
        auto t0 = Clock::now();
        fn(work.data());
        auto t1 = Clock::now();
        double ns = std::chrono::duration<double,std::nano>(t1-t0).count()/original.size();
        if (expected.size()>0 && work != expected) {std::cerr << "FAILED: " << name << "\n"; std::exit(1);}
        best=std::min(best,ns); total+=ns;
    }
    std::cout << std::setw(14) << std::left << name << " "
              << std::fixed << std::setprecision(3)
              << "best=" << std::setw(9) << best
              << " mean=" << total/trials << " ns/K\n" << std::flush;
}

int main(int argc,char** argv) {
    if (argc<3 || argc>4) {std::cerr << "Usage: " << argv[0] << " N K [trials]\n";return 1;}
    const u32 N=std::stoul(argv[1]), K=std::stoul(argv[2]);
    const int trials=argc==4 ? std::stoi(argv[3]) : 1;
    bool check=false;
    if (K<1 || K>N || trials<1) return 1;
    const u32 m=N-K+1;
    std::cout << "N="<<N<<" K="<<K<<" m="<<m<<" trials="<<trials<<"\n";
    std::vector<u32> original(K), expected, work(K);
    printf("Generating data to be sorted\n");
    polya(N,K,original.data());
    printf("Starting tests\n");
    run("pdqsort",[&](u32* a){boost::sort::pdqsort(a,a+K);},original,expected,work,trials);
    expected=work;
    run("one-level",[&](u32* a){various_sorts::bucket_sort(a,K,m);},original,expected,work,trials);
    if(m<K)run("counting",[&](u32* a){various_sorts::counting_sort(a,K,m);},original,expected,work,trials);
    for (u32 c: {1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192})
        run((std::string("two-")+std::to_string(c)).c_str(),
            [&,c](u32* a){various_sorts::two_layer_bucket_sort(a,K,m,c);},
            original,expected,work,trials);
}
