# sort_curves 2-opt, three ways: exhaustive, windowed, pruned

Run with Rhino open. For timings, quote the idle-machine rerun in
`../20261216-darwin-x86_64-idle/` instead; travel, passes and pair checks are
the same in both.

Run 2026-12-15 22:56–23:58 by `benchmarks/native/two_opt_three_way/run.sh`.
Native only, no Python: the numbers below are the algorithm, not the call.

| Environment | |
|---|---|
| OS | macOS 13.4, Darwin 22.5.0 (x86_64) |
| CPU | Intel Core i7-9750H @ 2.60 GHz, 6 cores / 12 threads, 32 GB |
| Toolchain | Apple clang 14.0.3, `-std=c++17 -O2 -ffp-contract=off -pthread`, single-threaded |
| Binaries | `bench_time` 94,312 bytes, sha256 `f58fe4734c135c9d…`; `bench_count` 94,312 bytes, sha256 `c3229ddc20136805…`; built 2026-12-15 22:55, not committed (see below) |
| Machine state | **Rhino 8 open throughout, using about one core.** Load averages are in the log at the end. Treat the timings as upper bounds; travel, passes and pair checks are deterministic and unaffected |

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
| 1,000 | exhaustive | 21,245.8 (20,912.1–21,562.6) | +0.00% (+0.00–+0.00) | 31.6 (23.5–43.9) | 2,824,839 (1,994,004–3,988,008) | 4/5/8 |
| 1,000 | windowed | 21,203.4 (20,981.6–21,592.0) | -0.19% (-1.32–+0.60) | 283.8 (281.4–286.9) | 1,986,016 (1,986,016–1,986,016) | 4 |
| 1,000 | pruned | 20,974.0 (20,844.2–21,165.2) | -1.27% (-1.84–-0.32) | 7.1 (6.0–8.0) | 5,172 (4,422–5,799) | 6/7/8 |
| 2,000 | exhaustive | 27,799.8 (27,353.1–28,319.5) | +0.00% (+0.00–+0.00) | 153.0 (128.1–177.3) | 13,979,007 (11,982,006–15,976,008) | 6/7/8 |
| 2,000 | windowed | 28,084.5 (27,981.6–28,189.1) | +1.04% (-0.46–+2.30) | 1,303.6 (1,129.3–1,599.9) | 7,948,035 (6,954,532–9,935,040) | 7/10 |
| 2,000 | pruned | 27,924.1 (27,737.7–28,169.5) | +0.46% (-0.53–+1.87) | 19.5 (15.8–23.8) | 12,897 (11,025–14,783) | 7/9/10 |
| 5,000 | exhaustive | 40,544.3 (40,298.9–40,997.0) | +0.00% (+0.00–+0.00) | 1,512.4 (1,479.9–1,535.9) | 124,925,010 (124,925,010–124,925,010) | 10 |
| 5,000 | windowed | 40,428.9 (40,205.8–40,747.2) | -0.28% (-0.61–-0.01) | 9,274.5 (9,198.4–9,336.0) | 49,690,089 (49,690,086–49,690,091) | 20 |
| 5,000 | pruned | 40,269.6 (40,082.6–40,465.1) | -0.67% (-1.30–-0.09) | 61.8 (50.5–73.0) | 42,413 (33,289–50,194) | 9/12/14 |
| 12,000 | exhaustive | 58,164.4 (57,835.2–58,441.6) | +0.00% (+0.00–+0.00) | 13,478.5 (11,404.3–15,805.8) | 887,778,012 (719,820,010–1,079,730,015) | 10/12/15 |
| 12,000 | windowed | 59,567.2 (59,267.2–59,867.0) | +2.41% (+1.80–+3.51) | 25,416.7 (24,049.2–27,594.2) | 119,270,137 (119,270,120–119,270,163) | 20 |
| 12,000 | pruned | 57,735.2 (57,512.0–57,984.9) | -0.74% (-0.87–-0.56) | 191.4 (169.7–208.9) | 109,048 (100,701–116,977) | 12/13/14 |
| 25,000 | exhaustive | 80,464.9 (80,316.6–80,667.0) | +0.00% (+0.00–+0.00) | 69,369.7 (62,027.9–75,161.5) | 4,999,400,016 (4,062,012,513–5,624,325,018) | 13/17/18 |
| 25,000 | windowed | 86,789.1 (86,289.3–87,593.2) | +7.86% (+6.97–+8.93) | 45,363.1 (43,939.9–47,389.4) | 248,490,214 (248,490,188–248,490,240) | 20 |
| 25,000 | pruned | 80,196.4 (79,953.0–80,389.1) | -0.33% (-0.45–-0.20) | 486.0 (480.6–491.8) | 274,439 (260,108–292,372) | 15/16/17 |
| 50,000 | exhaustive | 111,338.7 (111,173.3–111,635.7) | +0.00% (+0.00–+0.00) | 349,895.7 (318,523.5–370,818.9) | 22,915,291,685 (21,248,725,017–24,998,500,020) | 17/18/20 |
| 50,000 | windowed | 126,748.6 (126,162.4–127,181.1) | +13.84% (+13.48–+14.36) | 103,474.8 (92,440.5–115,521.6) | 496,990,362 (496,990,280–496,990,411) | 20 |
| 50,000 | pruned | 111,120.3 (110,916.8–111,245.2) | -0.20% (-0.35–-0.01) | 1,910.3 (1,544.6–2,553.2) | 615,021 (602,934–636,462) | 18/19 |

## Runtime growth

Least-squares slope of log(2-opt ms) against log(n) over the six sizes:

- exhaustive: LSQ fit over 6 sizes on means: n^2.40; per-seed fits 2.35–2.44; endpoints 1000→50000: n^2.38
- windowed: LSQ fit over 6 sizes on means: n^1.47; per-seed fits 1.44–1.50; endpoints 1000→50000: n^1.51
- pruned: LSQ fit over 6 sizes on means: n^1.38; per-seed fits 1.32–1.49; endpoints 1000→50000: n^1.43

Pruned at 50,000 seed 1 ran once at 2,553 ms against 1,545 and 1,633 ms for the
other seeds, both best of two; the fit is sensitive to that point.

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
on 2026-12-16 at n = 1,000 and 2,000.

## Load during the run

| step done | time | load averages (1, 5, 15 min) |
|---|---|---|
| start | 22:56:17 | 6.46 6.70 6.17 |
| time n=1000 | 22:56:22 | 6.47 6.70 6.18 |
| time n=2000 | 22:56:33 | 6.73 6.74 6.20 |
| time n=5000 | 22:57:12 | 5.80 6.50 6.13 |
| time n=12000 | 22:59:14 | 7.47 6.85 6.31 |
| time n=25000 | 23:05:08 | 6.00 6.60 6.40 |
| time n=50000 | 23:28:15 | 4.04 6.25 7.03 |
| count n=1000 | 23:28:16 | 4.04 6.25 7.03 |
| count n=2000 | 23:28:19 | 4.04 6.25 7.03 |
| count n=5000 | 23:28:47 | 3.70 5.96 6.89 |
| count n=12000 | 23:30:22 | 4.05 5.52 6.63 |
| count n=25000 | 23:35:51 | 5.05 4.73 5.85 |
| count n=50000 | 23:57:09 | 4.52 4.52 4.90 |
| end | 23:58:38 | 4.05 4.37 4.80 |
