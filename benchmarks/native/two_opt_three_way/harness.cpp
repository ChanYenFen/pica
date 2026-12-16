#include "probes.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <string>
#include <vector>
#include <algorithm>

namespace probe {
long long pair_checks = 0;
int passes = 0;
std::chrono::steady_clock::time_point t_greedy_done, t_twoopt_done;
std::vector<int> greedy_order, greedy_rev;
void greedy_done(const int* order, const int* rev, int n) {
    greedy_order.assign(order, order + n);
    greedy_rev.assign(rev, rev + n);
    t_greedy_done = std::chrono::steady_clock::now();   // copy happens before the clock starts
}
}

extern "C" void sort_curves_archive(const double*, int, const double*, int, int, int, int, int,
                                    int*, int*, double*);
extern "C" void sort_curves_pruned(const double*, int, const double*, int, int, int, int,
                                   int*, int*, double*);

struct Run { double travel, twoopt_ms, greedy_ms; int passes; long long checks; };

static Run run_once(const std::string& method, const std::vector<double>& ep, int n, int max_passes) {
    std::vector<int> order(n), rev(n);
    std::vector<double> travel(n * 6);
    const double start[3] = {0.0, 0.0, 0.0};   // the Python wrapper's default start
    probe::pair_checks = 0;
    probe::passes = 0;
    auto t0 = std::chrono::steady_clock::now();
    if (method == "exhaustive")
        sort_curves_archive(ep.data(), n, start, 1, max_passes, 12, 1, 1, order.data(), rev.data(), travel.data());
    else if (method == "windowed")
        sort_curves_archive(ep.data(), n, start, 1, max_passes, 12, 1, 2, order.data(), rev.data(), travel.data());
    else if (method == "pruned")
        sort_curves_pruned(ep.data(), n, start, 1, max_passes, 12, 1, order.data(), rev.data(), travel.data());
    else { fprintf(stderr, "bad method\n"); exit(2); }
    Run r;
    r.greedy_ms = std::chrono::duration<double, std::milli>(probe::t_greedy_done - t0).count();
    r.twoopt_ms = std::chrono::duration<double, std::milli>(probe::t_twoopt_done - probe::t_greedy_done).count();
    r.passes = probe::passes;
    r.checks = probe::pair_checks;
    // Travel as benchmarks/python/cases.travel_distance: gaps between consecutive curves.
    double t = 0.0;
    for (int k = 1; k < n; ++k)
        t += std::hypot(travel[k * 6 + 3] - travel[k * 6 + 0], travel[k * 6 + 4] - travel[k * 6 + 1]);
    r.travel = t;
    return r;
}

int main(int argc, char** argv) {
    // bench_time|bench_count <data_dir> <mode: time|count> <max_passes> <n,n,...> <seed,seed,...> <method,method,...>
    if (argc != 7) { fprintf(stderr, "usage\n"); return 2; }
    std::string dir = argv[1], mode = argv[2];
    int max_passes = atoi(argv[3]);
    auto split = [](const char* s) { std::vector<std::string> v; std::string cur;
        for (const char* p = s; ; ++p) { if (*p == ',' || !*p) { v.push_back(cur); cur.clear(); if (!*p) break; } else cur += *p; }
        return v; };
    auto ns = split(argv[4]), seeds = split(argv[5]), methods = split(argv[6]);
#if COUNT_PAIRS
    if (mode != "count") { fprintf(stderr, "count build: mode must be count\n"); return 2; }
#else
    if (mode != "time") { fprintf(stderr, "time build: mode must be time\n"); return 2; }
#endif
    printf("n,method,seed,max_passes,travel,passes,%s\n",
           mode == "time" ? "twoopt_ms_min,reps,greedy_ms_min" : "pair_checks");
    fflush(stdout);
    for (auto& ns_ : ns) for (auto& sd : seeds) {
        int n = atoi(ns_.c_str());
        std::string path = dir + "/seg_n" + ns_ + "_s" + sd + ".bin";
        FILE* f = fopen(path.c_str(), "rb");
        if (!f) { fprintf(stderr, "missing %s\n", path.c_str()); return 1; }
        std::vector<double> ep(n * 6);
        if (fread(ep.data(), sizeof(double), ep.size(), f) != ep.size()) { fprintf(stderr, "short\n"); return 1; }
        fclose(f);
        std::vector<int> ref_order, ref_rev;
        for (auto& m : methods) {
            Run best{}; int reps = 0; double spent = 0.0;
            double best_ms = 1e300, best_greedy = 1e300; double travel0 = -1; int passes0 = -1;
            do {
                Run r = run_once(m, ep, n, max_passes);
                // Same greedy start for every method, checked rather than assumed.
                if (ref_order.empty()) { ref_order = probe::greedy_order; ref_rev = probe::greedy_rev; }
                else if (probe::greedy_order != ref_order || probe::greedy_rev != ref_rev) {
                    fprintf(stderr, "GREEDY MISMATCH n=%d seed=%s method=%s\n", n, sd.c_str(), m.c_str()); return 3; }
                if (travel0 < 0) { travel0 = r.travel; passes0 = r.passes; best = r; }
                else if (r.travel != travel0 || r.passes != passes0) { fprintf(stderr, "NONDETERMINISTIC\n"); return 4; }
                best_ms = std::min(best_ms, r.twoopt_ms);
                best_greedy = std::min(best_greedy, r.greedy_ms);
                spent += r.greedy_ms + r.twoopt_ms;
                ++reps;
            } while (mode == "time" && reps < 5 && spent < 2000.0);
            if (mode == "time")
                printf("%d,%s,%s,%d,%.6f,%d,%.3f,%d,%.3f\n", n, m.c_str(), sd.c_str(), max_passes,
                       best.travel, best.passes, best_ms, reps, best_greedy);
            else
                printf("%d,%s,%s,%d,%.6f,%d,%lld\n", n, m.c_str(), sd.c_str(), max_passes,
                       best.travel, best.passes, best.checks);
            fflush(stdout);
        }
    }
    return 0;
}
