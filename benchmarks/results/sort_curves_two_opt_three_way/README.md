# sort_curves 2-opt, three ways

Exhaustive, windowed and pruned 2-opt on the same inputs and the same greedy
start, from `benchmarks/native/two_opt_three_way/`. One folder per run; each
holds `summary.md` (environment, method, tables), `runs.csv` (one row per run),
and the raw output of the two builds.

| folder | machine state | quote it for |
|---|---|---|
| `20261215-darwin-x86_64-rhino-open/` | Rhino open, about one core busy; 1-min load 3.7–7.5 | travel, passes, pair checks |
| `20261216-darwin-x86_64-idle/` | Rhino and browsers closed; 1-min load 1.6–2.7 | everything, timings included |

Same machine (i7-9750H, macOS 13.4), same inputs, same compiler flags. Travel,
passes and pair checks are identical in every row of the two runs; only time
differs. Mean 2-opt ms, Rhino open → idle (idle / open):

| n | exhaustive | windowed | pruned |
|---|---|---|---|
| 1,000 | 31.6 → 21.7 (0.69×) | 283.8 → 200.1 (0.70×) | 7.1 → 5.4 (0.76×) |
| 2,000 | 153.0 → 108.6 (0.71×) | 1,303.6 → 898.9 (0.69×) | 19.5 → 13.3 (0.68×) |
| 5,000 | 1,512.4 → 1,010.1 (0.67×) | 9,274.5 → 6,682.5 (0.72×) | 61.8 → 43.3 (0.70×) |
| 12,000 | 13,478.5 → 9,151.3 (0.68×) | 25,416.7 → 17,276.3 (0.68×) | 191.4 → 129.6 (0.68×) |
| 25,000 | 69,369.7 → 53,795.6 (0.78×) | 45,363.1 → 36,699.2 (0.81×) | 486.0 → 389.6 (0.80×) |
| 50,000 | 349,895.7 → 248,266.4 (0.71×) | 103,474.8 → 78,405.7 (0.76×) | 1,910.3 → 1,270.9 (0.67×) |
