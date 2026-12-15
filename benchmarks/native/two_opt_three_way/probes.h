// Measurement probes. Inserted into copies of the library sources only.
#pragma once
#include <chrono>
#include <vector>
namespace probe {
extern long long pair_checks;
extern int passes;
extern std::chrono::steady_clock::time_point t_greedy_done, t_twoopt_done;
extern std::vector<int> greedy_order, greedy_rev;
void greedy_done(const int* order, const int* rev, int n);
}
#define PROBE_GREEDY_DONE() probe::greedy_done(out_order, out_reversal, n)
#define PROBE_TWOOPT_DONE() (probe::t_twoopt_done = std::chrono::steady_clock::now())
#define PROBE_PASS() (++probe::passes)
#if COUNT_PAIRS
#define PROBE_PAIR() (++probe::pair_checks)
#else
#define PROBE_PAIR() ((void)0)
#endif
