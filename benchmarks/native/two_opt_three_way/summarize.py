import csv, math, sys
from collections import defaultdict
d = sys.argv[1]
T = {(int(r["n"]), r["method"], int(r["seed"])): r for r in csv.DictReader(open(d + "/time.csv"))}
C = {(int(r["n"]), r["method"], int(r["seed"])): r for r in csv.DictReader(open(d + "/count.csv"))}
assert T.keys() == C.keys(), "time and count runs cover different cases"
for k in T:   # the two builds must have computed the same tours
    assert T[k]["travel"] == C[k]["travel"] and T[k]["passes"] == C[k]["passes"], k
methods = ["exhaustive", "windowed", "pruned"]
ns = sorted({k[0] for k in T}); seeds = sorted({k[2] for k in T})
rows = []
for n in ns:
    for m in methods:
        for s in seeds:
            t, c = T[(n, m, s)], C[(n, m, s)]
            ex = float(T[(n, "exhaustive", s)]["travel"])
            tr = float(t["travel"])
            rows.append(dict(n=n, method=m, seed=s, tour_length=round(tr, 1),
                             pct_vs_exhaustive=round(100 * (tr - ex) / ex, 2),
                             runtime_ms=round(float(t["twoopt_ms_min"]), 1),
                             pair_checks=int(c["pair_checks"]),
                             passes=int(t["passes"]), reps=int(t["reps"]),
                             greedy_ms=round(float(t["greedy_ms_min"]), 1)))
with open(d + "/two_opt_sort_curves.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), lineterminator="\n"); w.writeheader(); w.writerows(rows)

def stats(v): return sum(v) / len(v), min(v), max(v)
print("| n | method | tour length mean (min–max) | % vs exhaustive mean (min–max) | 2-opt ms mean (min–max) | pair checks mean (min–max) | passes |")
print("|---|---|---|---|---|---|---|")
for n in ns:
    for m in methods:
        g = [r for r in rows if r["n"] == n and r["method"] == m]
        L = stats([r["tour_length"] for r in g]); P = stats([r["pct_vs_exhaustive"] for r in g])
        R = stats([r["runtime_ms"] for r in g]); K = stats([r["pair_checks"] for r in g])
        ps = sorted({r["passes"] for r in g})
        print("| {:,} | {} | {:,.1f} ({:,.1f}–{:,.1f}) | {:+.2f}% ({:+.2f}–{:+.2f}) | {:,.1f} ({:,.1f}–{:,.1f}) | {:,.0f} ({:,}–{:,}) | {} |".format(
            n, m, *L, *P, *R, K[0], K[1], K[2], "/".join(map(str, ps))))

def slope(xs, ys):
    lx = [math.log(x) for x in xs]; ly = [math.log(y) for y in ys]
    mx, my = sum(lx) / len(lx), sum(ly) / len(ly)
    return sum((a - mx) * (b - my) for a, b in zip(lx, ly)) / sum((a - mx) ** 2 for a in lx)
for m in methods:
    mean_rt = [stats([r["runtime_ms"] for r in rows if r["n"] == n and r["method"] == m])[0] for n in ns]
    per_seed = [slope(ns, [next(r["runtime_ms"] for r in rows if r["n"] == n and r["method"] == m and r["seed"] == s) for n in ns]) for s in seeds]
    end = math.log(mean_rt[-1] / mean_rt[0]) / math.log(ns[-1] / ns[0])
    print("{}: LSQ fit over {} sizes on means: n^{:.2f}; per-seed fits {:.2f}–{:.2f}; endpoints {}→{}: n^{:.2f}".format(
        m, len(ns), slope(ns, mean_rt), min(per_seed), max(per_seed), ns[0], ns[-1], end))
