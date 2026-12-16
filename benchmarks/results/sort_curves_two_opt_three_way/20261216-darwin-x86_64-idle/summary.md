# sort_curves 2-opt, three ways: exhaustive, windowed, pruned

The idle-machine run. The same run with Rhino open is in
`../20261215-darwin-x86_64-rhino-open/`; see `../README.md` for the two side by side.

Run 2026-12-16 00:11–00:59 by `benchmarks/native/two_opt_three_way/run.sh`.
Native only, no Python: the numbers below are the algorithm, not the call.

| Environment | |
|---|---|
| OS | macOS 13.4, Darwin 22.5.0 (x86_64) |
| CPU | Intel Core i7-9750H @ 2.60 GHz, 6 cores / 12 threads, 32 GB |
| Toolchain | Apple clang 14.0.3, `-std=c++17 -O2 -ffp-contract=off -pthread`, single-threaded |
| Binaries | `bench_time` 94,312 bytes, sha256 `e0754dc5f591313b…`; `bench_count` 94,312 bytes, sha256 `dba3e1b94d2faa45…`; built 2026-12-16 00:04, not committed (see below) |
| Machine state | Rhino and browsers closed; VS Code and Claude Code stayed open, since they ran the benchmark. Started once the 1-minute load average fell below 2.0 (after 4 min of waiting); during the run it was 1.6–2.7, about 1 of which is the benchmark itself. Log at the end |

## What was measured

- **exhaustive** and **windowed**: `src/pica_core/native/archive/sort_curves_v2_with_windowed_2opt.cpp`,
  the last version that carried windowed, with `two_opt_mode` 1 and 2.
- **pruned**: `src/pica_core/native/sort_curves.cpp` as on `main` at `ece348e`.

Both are compiled from copies with probes inserted by `patch.py` and nothing
else changed. `sort_points` is not here because it never had a windowed path.

- Input: `make_segments(n, seed)` from `benchmarks/python/cases.py`, seeds 1–3,
  n = 1,000 / 2,000 / 5,000 / 12,000 / 25,000 / 50,000. Start at the origin,
  `if_flip` on, `max_passes` 20 (what shipped callers use; `cases.py`'s 10 is
  not used here).
- **Same greedy start**: every run's greedy order and reversals were compared
  with the first method's, and the harness stops on any difference. None.
- **tour_length**: gaps between consecutive curves, as `cases.travel_distance`.
- **runtime_ms**: the 2-opt phase only, greedy excluded. Minimum of up to 5 runs,
  stopping once 2 s are spent, so exhaustive and windowed above n = 5,000 and
  pruned at 50,000 seed 1 ran once.
- **pair_checks**: candidate (i, j) moves whose cost change was computed. Counted
  by a second build (`COUNT_PAIRS=1`) so the counter does not slow the timed one;
  both builds produced the same travel and passes in every case.
- **greedy_ms** (CSV only) is each version's own greedy code — the old k-NN
  widening walk for the archive, live counts for pruned. The orders are
  identical, the timings are not comparable.

Files: `runs.csv` (one row per run), `raw-time.csv` and `raw-count.csv` (full
precision, straight from the two builds).

## Means over seeds (min–max)

| n | method | tour length mean (min–max) | % vs exhaustive mean (min–max) | 2-opt ms mean (min–max) | pair checks mean (min–max) | passes |
|---|---|---|---|---|---|---|
| 1,000 | exhaustive | 21,245.8 (20,912.1–21,562.6) | +0.00% (+0.00–+0.00) | 21.7 (15.4–30.8) | 2,824,839 (1,994,004–3,988,008) | 4/5/8 |
| 1,000 | windowed | 21,203.4 (20,981.6–21,592.0) | -0.19% (-1.32–+0.60) | 200.1 (198.1–202.5) | 1,986,016 (1,986,016–1,986,016) | 4 |
| 1,000 | pruned | 20,974.0 (20,844.2–21,165.2) | -1.27% (-1.84–-0.32) | 5.4 (4.4–6.1) | 5,172 (4,422–5,799) | 6/7/8 |
| 2,000 | exhaustive | 27,799.8 (27,353.1–28,319.5) | +0.00% (+0.00–+0.00) | 108.6 (94.3–124.4) | 13,979,007 (11,982,006–15,976,008) | 6/7/8 |
| 2,000 | windowed | 28,084.5 (27,981.6–28,189.1) | +1.04% (-0.46–+2.30) | 898.9 (781.9–1,126.6) | 7,948,035 (6,954,532–9,935,040) | 7/10 |
| 2,000 | pruned | 27,924.1 (27,737.7–28,169.5) | +0.46% (-0.53–+1.87) | 13.3 (10.9–15.6) | 12,897 (11,025–14,783) | 7/9/10 |
| 5,000 | exhaustive | 40,544.3 (40,298.9–40,997.0) | +0.00% (+0.00–+0.00) | 1,010.1 (1,000.3–1,024.1) | 124,925,010 (124,925,010–124,925,010) | 10 |
| 5,000 | windowed | 40,428.9 (40,205.8–40,747.2) | -0.28% (-0.61–-0.01) | 6,682.5 (6,632.3–6,771.0) | 49,690,089 (49,690,086–49,690,091) | 20 |
| 5,000 | pruned | 40,269.6 (40,082.6–40,465.1) | -0.67% (-1.30–-0.09) | 43.3 (34.7–50.6) | 42,413 (33,289–50,194) | 9/12/14 |
| 12,000 | exhaustive | 58,164.4 (57,835.2–58,441.6) | +0.00% (+0.00–+0.00) | 9,151.3 (7,431.8–11,129.1) | 887,778,012 (719,820,010–1,079,730,015) | 10/12/15 |
| 12,000 | windowed | 59,567.2 (59,267.2–59,867.0) | +2.41% (+1.80–+3.51) | 17,276.3 (17,239.6–17,335.1) | 119,270,137 (119,270,120–119,270,163) | 20 |
| 12,000 | pruned | 57,735.2 (57,512.0–57,984.9) | -0.74% (-0.87–-0.56) | 129.6 (125.2–135.3) | 109,048 (100,701–116,977) | 12/13/14 |
| 25,000 | exhaustive | 80,464.9 (80,316.6–80,667.0) | +0.00% (+0.00–+0.00) | 53,795.6 (43,653.6–60,658.8) | 4,999,400,016 (4,062,012,513–5,624,325,018) | 13/17/18 |
| 25,000 | windowed | 86,789.1 (86,289.3–87,593.2) | +7.86% (+6.97–+8.93) | 36,699.2 (36,657.8–36,744.4) | 248,490,214 (248,490,188–248,490,240) | 20 |
| 25,000 | pruned | 80,196.4 (79,953.0–80,389.1) | -0.33% (-0.45–-0.20) | 389.6 (386.0–395.1) | 274,439 (260,108–292,372) | 15/16/17 |
| 50,000 | exhaustive | 111,338.7 (111,173.3–111,635.7) | +0.00% (+0.00–+0.00) | 248,266.4 (231,432.5–268,733.8) | 22,915,291,685 (21,248,725,017–24,998,500,020) | 17/18/20 |
| 50,000 | windowed | 126,748.6 (126,162.4–127,181.1) | +13.84% (+13.48–+14.36) | 78,405.7 (78,147.3–78,648.8) | 496,990,362 (496,990,280–496,990,411) | 20 |
| 50,000 | pruned | 111,120.3 (110,916.8–111,245.2) | -0.20% (-0.35–-0.01) | 1,270.9 (1,232.3–1,308.4) | 615,021 (602,934–636,462) | 18/19 |

## Runtime growth

Least-squares slope of log(2-opt ms) against log(n) over the six sizes:

- exhaustive: LSQ fit over 6 sizes on means: n^2.41; per-seed fits 2.35–2.45; endpoints 1000→50000: n^2.39
- windowed: LSQ fit over 6 sizes on means: n^1.50; per-seed fits 1.48–1.52; endpoints 1000→50000: n^1.53
- pruned: LSQ fit over 6 sizes on means: n^1.37; per-seed fits 1.34–1.43; endpoints 1000→50000: n^1.40

## Read before quoting

- Windowed reaches the 20-pass cap at every n ≥ 5,000, and exhaustive at
  50,000 seed 3. Those rows are tours after 20 passes, not converged tours.
- Pruned is shorter than exhaustive in 16 of 18 pairs; it is longer at 2,000
  seeds 2 (+0.04%) and 3 (+1.87%).

## Cross-check against committed results

Travel is deterministic, so it should reproduce the Windows runs to the digit.

| n | method | seed | passes | here | committed | |
|---|---|---|---|---|---|---|
| 12000 | windowed | 1 | 10 | 62168.6 | 62168.6 | same |
| 25000 | windowed | 1 | 10 | 90680.5 | 90680.5 | same |
| 50000 | windowed | 1 | 10 | 131942.5 | 131942.5 | same |
| 12000 | exhaustive | 1 | 10 | 58444.6 | 58444.6 | same |
| 25000 | exhaustive | 1 | 20 | 80316.6 | 80316.6 | same |
| 25000 | windowed | 1 | 20 | 86484.7 | 86484.7 | same |
| 50000 | exhaustive | 1 | 20 | 111173.3 | 111173.3 | same |
| 50000 | windowed | 1 | 20 | 126162.4 | 126162.4 | same |
| 50000 | pruned | 1 | 20 | 110916.8 | 110916.8 | same |
| 2000 | exhaustive | 1 | 20 (converged at 6) | 28319.5 | 28319.5 | same |
| 2000 | windowed | 1 | 20 (converged at 10) | 28189.1 | 28189.1 | same |

All against `baseline-windows-amd64-20260914-*-heavy`:

- 10 passes: `sort_curves_crossover`.
- 20 passes at 25,000 and 50,000, exhaustive and windowed: `sort_curves_passes`,
  which sweeps the pass cap at seed 1 — the same inputs and settings as the
  seed-1 rows here. 50,000 exhaustive is also in `sort_curves_prune_check-exhaustive`.
- 20 passes at 50,000, pruned: `sort_curves_prune_check-pruned` and
  `sort_curves_convergence-pruned-extended`.
- 2,000: `sort_curves_crossover` at 10 passes; both methods had stopped
  improving by then, so 20 gives the same tour.

Those files also carry timings for the seed-1 rows. They are not merged in:
another machine, through Python, greedy included. Seeds 2 and 3, the 20-pass
rows below 25,000, and the pair counts have not been recorded before.

## Binaries

Like `bench_core`, the harness is built on demand and not committed. A rebuild
gives a different sha256 but the same travel, passes and pair counts — checked
on 2026-12-16 at n = 1,000 and 2,000. This run used that rebuild, and its
travel, passes and pair counts match the 2026-12-15 run in every row.

## Load during the run

| step done | time | load averages (1, 5, 15 min) |
|---|---|---|
| start | 00:11:54 | 1.89 5.47 5.62 |
| time n=1000 | 00:11:58 | 1.90 5.41 5.60 |
| time n=2000 | 00:12:07 | 2.21 5.37 5.58 |
| time n=5000 | 00:12:34 | 2.00 5.06 5.46 |
| time n=12000 | 00:13:57 | 2.25 4.41 5.17 |
| time n=25000 | 00:18:37 | 2.28 3.13 4.37 |
| time n=50000 | 00:35:18 | 2.50 2.25 2.84 |
| count n=1000 | 00:35:19 | 2.50 2.25 2.84 |
| count n=2000 | 00:35:22 | 2.38 2.23 2.83 |
| count n=5000 | 00:35:45 | 2.05 2.16 2.79 |
| count n=12000 | 00:37:06 | 1.59 1.99 2.66 |
| count n=25000 | 00:41:44 | 1.76 1.89 2.43 |
| count n=50000 | 00:58:40 | 2.66 2.16 2.16 |
| end | 00:59:55 | 2.05 2.07 2.12 |
