# native vs Python -- where each call's time goes

`native` is the algorithm alone (`benchmarks/native/bench_core`). `python` is the same call through the wrapper (`benchmarks/python/run.py`): ctypes, marshaling and wrapper included. `bridge` is the difference.

| | |
|---|---|
| Native toolchain | clang 14.0 |
| Python | 3.11.9 on Darwin x86_64 |
| DLL under test | `97062e7dcf0de11e...` built 2026-12-09T23:05:24 |

## `build_turn_waypoints`

| geometry | theta_max_deg | out_n | native | python | bridge | native % |
|---|---|---|---|---|---|---|
| straight | 30 | 2 | 0.117 us | 5.42 us | 5.31 us | 2.2% |
| straight | 10 | 2 | 0.167 us | 5.40 us | 5.23 us | 3.1% |
| straight | 5 | 2 | 0.174 us | 5.68 us | 5.51 us | 3.1% |
| straight | 1 | 2 | 0.136 us | 6.02 us | 5.88 us | 2.3% |
| right_angle | 30 | 6 | 0.231 us | 5.89 us | 5.66 us | 3.9% |
| right_angle | 10 | 12 | 0.341 us | 6.92 us | 6.58 us | 4.9% |
| right_angle | 5 | 20 | 0.375 us | 8.60 us | 8.23 us | 4.4% |
| right_angle | 1 | 92 | 0.525 us | 19.21 us | 18.68 us | 2.7% |
| hairpin | 30 | 8 | 0.152 us | 6.19 us | 6.03 us | 2.5% |
| hairpin | 10 | 20 | 0.236 us | 8.02 us | 7.78 us | 2.9% |
| hairpin | 5 | 38 | 0.311 us | 10.68 us | 10.37 us | 2.9% |
| hairpin | 1 | 182 | 0.771 us | 34.12 us | 33.35 us | 2.3% |

## `redistribute_arc_lengths`

| band | corners | mode | input_n | out_n | native | python | bridge | native % |
|---|---|---|---|---|---|---|---|---|
| 2-8 | 0 | 0 | 101 | 367 | 1.828 us | 19.01 us | 17.18 us | 9.6% |
| 2-8 | 0 | 0 | 1001 | 367 | 1.828 us | 19.16 us | 17.33 us | 9.5% |
| 2-8 | 0 | 0 | 10001 | 367 | 1.828 us | 20.02 us | 18.19 us | 9.1% |
| 2-8 | 0 | 0 | 100001 | 367 | 1.828 us | 23.73 us | 21.90 us | 7.7% |
| 8-20 | 0 | 0 | 10001 | 102 | 0.516 us | 7.31 us | 6.79 us | 7.1% |
| 2-8 | 0 | 0 | 10001 | 367 | 1.828 us | 15.19 us | 13.36 us | 12.0% |
| 0.5-2 | 0 | 0 | 10001 | 1464 | 7.150 us | 46.14 us | 38.98 us | 15.5% |
| 0.2-0.8 | 0 | 0 | 10001 | 3657 | 18.010 us | 109.14 us | 91.13 us | 16.5% |
| 0.5-2 | 0 | 0 | 10001 | 1464 | 7.150 us | 46.61 us | 39.46 us | 15.3% |
| 0.5-2 | 10 | 0 | 10001 | 1465 | 6.995 us | 54.02 us | 47.02 us | 12.9% |
| 0.5-2 | 100 | 0 | 10001 | 1462 | 5.977 us | 75.27 us | 69.29 us | 7.9% |
| 0.5-2 | 1000 | 0 | 10001 | 1557 | 6.189 us | 300.46 us | 294.27 us | 2.1% |
| 0.5-2 | 0 | 0 | 10001 | 1464 | 7.150 us | 46.47 us | 39.32 us | 15.4% |
| 0.5-2 | 0 | 1 | 10001 | 714 | 5.277 us | 26.90 us | 21.62 us | 19.6% |

`input_n` is a Python-side axis only -- the native call does not receive it, so one native row is compared against every Python row that varies it.

## `point_in_curve`

| n | v | shape | where | tol | out_n | native | python | bridge | native % |
|---|---|---|---|---|---|---|---|---|---|
| 1000 | 1000 | circle | uniform | 0 | -- | 77.168 us | 710.11 us | 632.94 us | 10.9% |
| 2000 | 1000 | circle | uniform | 0 | -- | -- | 1143.28 us | -- | -- |
| 4000 | 1000 | circle | uniform | 0 | -- | -- | 1943.11 us | -- | -- |
| 8000 | 1000 | circle | uniform | 0 | -- | 571.289 us | 3577.66 us | 3006.37 us | 16.0% |
| 16000 | 1000 | circle | uniform | 0 | -- | -- | 6787.16 us | -- | -- |
| 32000 | 1000 | circle | uniform | 0 | -- | -- | 13730.58 us | -- | -- |
| 64000 | 1000 | circle | uniform | 0 | -- | 5750.870 us | 27872.47 us | 22121.60 us | 20.6% |
| 8000 | 100 | circle | uniform | 0 | -- | 534.563 us | 3293.92 us | 2759.36 us | 16.2% |
| 8000 | 250 | circle | uniform | 0 | -- | -- | 3356.64 us | -- | -- |
| 8000 | 1000 | circle | uniform | 0 | -- | 571.289 us | 3911.97 us | 3340.68 us | 14.6% |
| 8000 | 4000 | circle | uniform | 0 | -- | -- | 5109.50 us | -- | -- |
| 8000 | 16000 | circle | uniform | 0 | -- | 1110.019 us | 8687.90 us | 7577.88 us | 12.8% |
| 8000 | 1000 | circle | uniform | 0 | -- | 571.289 us | 3506.55 us | 2935.26 us | 16.3% |
| 8000 | 1000 | circle | spread | 0 | -- | 155.812 us | 3214.56 us | 3058.74 us | 4.8% |
| 8000 | 1000 | circle | inside | 0 | -- | 553.133 us | 3388.41 us | 2835.28 us | 16.3% |
| 8000 | 1000 | circle | outside | 0 | -- | 50.605 us | 3007.74 us | 2957.14 us | 1.7% |
| 8000 | 1000 | circle | uniform | 0 | -- | 571.289 us | 3548.45 us | 2977.16 us | 16.1% |
| 8000 | 1000 | comb | uniform | 0 | -- | 25812.724 us | 26340.64 us | 527.92 us | 98.0% |
| 8000 | 1000 | circle | uniform | 0 | -- | 571.289 us | 3755.22 us | 3183.93 us | 15.2% |
| 8000 | 1000 | circle | uniform | 1 | -- | -- | 3876.16 us | -- | -- |
| 8000 | 1000 | circle | uniform | 10 | -- | -- | 4378.81 us | -- | -- |
| 8000 | 1000 | circle | uniform | 100 | -- | -- | 7515.21 us | -- | -- |

