# pica

A C++ library for large-scale geometry sequencing: it puts tens of thousands
of curves, points and regions in an order that makes one efficient path, and
supplies the geometry that ordering needs. Usable from Python or as a
[Grasshopper plug-in](src/gha/README.md) for the Rhino CAD software.

## Name

*Pica* is the magpie's genus; the Eurasian magpie is *Pica pica*. A magpie
builds a large domed nest, gathering a great many twigs one at a time and
fitting each into place until loose pieces become one structure. This library
does the same with geometry: it takes many scattered pieces and finds the
order that joins them into one path.

## Background

It began with one bottleneck in a computational design pipeline: sorting
thousands of geometries into an efficient traversal path. Grasshopper tools
are usually written for design-scale inputs — hundreds of elements. pica is
aimed at the other end: tens of thousands, where the choice of algorithm and
data structure decides whether a job takes seconds or minutes.

The first version was Python. The hot loops moved into C++ behind ctypes, and
the core has lived in C++ since. The shipped plug-in calls that core directly
from C#; Python stays as the prototyping and test layer, where every algorithm
is verified outside Rhino before it reaches the plug-in.

## Design

The C++ core is the engine; everything else is a caller. It takes and returns
plain coordinate arrays and never returns rendering instructions — how to draw
a result is always the caller's decision. That is what keeps it testable
without Rhino, and reusable from any front end.

```
  Pica.gha (C#)                 pica_core/ (Python)
  the shipped plug-in           the development interface
  Grasshopper users             tests · benchmarks · CAD scripting
          │                              │
          │  P/Invoke                    │  ctypes
          └──────────────┬───────────────┘
                         │  flat (x, y, z) arrays
                         │
                   Core (C++)
                   pure numerical geometry — no CAD dependency
```

Two callers, developed and released on different schedules:

- **`pica_core/` (Python)** is how the library is built and verified. It is
  the only way to exercise the core *outside* Rhino — `tests/` and
  `benchmarks/` both run on plain CPython — and it doubles as the scripting
  interface inside a CAD session. `src/gh/` holds GHPython component shells
  that hot-reload on edit, which is how results get checked *inside* Rhino.
- **`Pica.gha` (C#)** is the packaged product: two files dropped into
  Grasshopper's `Libraries` folder, for users who never touch Python. It
  P/Invokes the same binary rather than going through the Python bridge, and
  carries its own version number and compatibility promises — see
  [src/gha/README.md](src/gha/README.md).

## Modules

| Module | Purpose | Status |
|--------|---------|--------|
| `sort_curves` | greedy k-NN + 2-opt ordering of curves to minimize travel (direction-aware: reversal flags + optional per-segment travel points) | ✅ |
| `sort_points` | single-point sibling of `sort_curves` (no direction/reversal concept) | ✅ |
| `redistribute_arc_lengths` | redistribute arc lengths to a density gradient (dense_center / dense_sides), preserving named corner positions | ✅ |
| `build_turn_waypoints` | travel path between two segments: extends each end into the gap, then fillets both corners so no waypoint turns by more than `theta_max_deg` (**2D only** — the ABI takes x/y, no Z) | ✅ |
| `shatter_at_crossings` | cuts segments where they meet and opens a gap of `gap_d` there, so paths no longer touch; covers both a crossing and a T-junction, within a `touch_tol` given in model units. Input order decides which of a meeting pair yields; segments overlapping along a line are left uncut (**2D only**, z interpolated along the segment) | ✅ |
| `point_in_curve` | classifies query points against one closed polyline: outside / coincident / inside. For the common case of many query points coplanar with the curve, where it costs far less per point than Grasshopper's own Point In Curve — which stays the general one (**2D only** — the caller discretizes the curve and projects into the working plane) | ✅ |
| `point_in_curves` | the same against several closed polylines, and which one: the first in input order to contain the point, or -1. Split from the singular the way Grasshopper splits Point In Curve from Point In Curves (**2D only**, as above) | ✅ |
| `coverage_hatch_region` | cuts a closed region (outer ring plus holes) into monotone cells and lays parallel fill lines across each, linked zig-zag or one-way into one polyline per cell, walkable four ways (**2D only**) | ✅ |
| `coverage_plan` | one continuous path over the region, no trims: orders the cells, picks each one's walk, and joins them with travels hidden under cells still to come. C++ port of `coverage_path.py`, which stays the reference the tests compare it with (**2D only**) | ✅ |
| `coverage_plan_outside` | the same with every travel outside the region and at least a clearance from it, each leaving a fill straight on along its last line; every line on the grid. Splits a cell in two only where the path could not otherwise reach it (**2D only**) | ✅ |
| `coverage_hatch_along` | `coverage_hatch_region` along given fill lines instead of a grid: open polylines, in order, possibly bent. Cuts the region into the runs of lines one zig-zag can walk. C++ port of `coverage_along.py` (**2D only**) | ✅ |
| `coverage_plan_along` | `coverage_plan` over those cells (**2D only**) | ✅ |
| `coverage_plan_outside_along` | `coverage_plan_outside` over those cells; each travel leaves a fill straight on from its last line's last segment (**2D only**) | ✅ |
| `resample_on_lattice` | resamples a path, given as runs, onto a staggered lattice: rows take the lattice's points, joins between rows its columns, free runs (travels) are split evenly by length, and steps under `min_step` are dropped. C++ port of `resample_on_lattice.py` (**2D only**) | ✅ |
| `curve_spacing` | how far each point along polyline A is from polyline B: A sampled evenly by arc length, both ends included, each sample measured in a straight line to the nearest point of B's segments, and flagged where it is over `max_spacing`. One way, A to B; brute force. C++ port of `curve_spacing.py` (3D) | ✅ |
| `warp_points` | moves points by the thin-plate spline through paired control points: every source point lands on its target, everything affine is reproduced exactly. `dim` 3 warps all of space (kernel r); `dim` 2 warps over a plane (kernel r² log r), the targets may leave it, and each point keeps its height above it. Refuses coincident, too few, or flat control points. C++ port of `warp_points.py` | ✅ |

## Layout

```
src/
├── pica_core/                          # pure-numeric core, no Rhino dependency
│   ├── native/                         # C++ source + compiled binaries
│   │   ├── sort_curves.cpp
│   │   ├── sort_points.cpp             # single-point sibling of sort_curves (no direction/reversal)
│   │   ├── redistribute_arc_lengths.cpp    # arc-length density redistribution (pure 1D, no kd-tree)
│   │   ├── build_turn_waypoints.cpp    # smooth polygonal turn between two path segments' headings
│   │   ├── shatter_at_crossings.cpp    # contact predicates + broad phase + shatter_at_crossings
│   │   ├── point_in_curve.cpp          # point-in-polygon against closed 2D polylines: both exports, one core
│   │   ├── coverage_path.cpp           # C++ port of coverage_path.py: hatch_region and plan, results by handle
│   │   ├── coverage_path/              # its parts, one stage each, included by coverage_path.cpp alone
│   │   ├── resample_on_lattice.cpp     # C++ port of resample_on_lattice.py
│   │   ├── curve_spacing.cpp           # C++ port of curve_spacing.py
│   │   ├── warp_points.cpp             # C++ port of warp_points.py
│   │   ├── abi_version.cpp             # pica_abi_version(): the number both wrappers check at load time
│   │   ├── nearest_unused.hpp          # greedy's nearest-unplaced-point search, shared by both sorts
│   │   ├── nanoflann.hpp               # vendored kd-tree (BSD 2-Clause)
│   │   ├── archive/                    # superseded reference implementations (the windowed 2-opt, measured and removed)
│   │   └── pica_core.dll               # official .cpp files compiled into one binary (also .dylib / .so per platform)
│   ├── native_bridge.py                # ctypes loading + signatures (platform-aware)
│   ├── geometry_utils.py               # Python-facing wrappers (sort_curves_native, sort_points_native, ...)
│   ├── coverage_path.py                # region -> cells -> fills -> travels -> ordered stitch path (pure Python, in progress)
│   ├── coverage_along.py               # cells and zig-zags along given fill lines, for coverage_path's plan (pure Python, the C++ port's reference)
│   ├── resample_on_lattice.py          # resample a path onto a staggered lattice (pure Python, the C++ port's reference)
│   ├── curve_spacing.py                # how far each point along one 3D polyline is from another, straight line, one way (pure Python, the C++ port's reference)
│   ├── warp_points.py                  # thin-plate spline warp through paired control points, in space or over a plane (pure Python, the C++ port's reference)
│   ├── misc.py                         # coordinate <-> flat-buffer marshaling
│   └── _reload.py                      # dev-mode module unloading for GH hot-reload
├── rhino_utils/                        # depends on RhinoCommon; logic complex/reusable enough not to be a thin GH shell
│   ├── divide_curves.py                # curve -> division points + arc lengths
│   ├── sample_curve_points.py          # arc lengths -> points on a curve
│   └── plane_rings.py                  # curves -> 2D rings in a working plane (coverage components)
├── gh/                                 # Rhino-side verification: GHPython shells, hot-reloaded on edit (GH I/O only)
│   ├── definitions/                    # .gh example files
│   └── *_component.py
└── gha/                                # the shipped plug-in: C# Pica.gha, P/Invoke into the same native library -- see src/gha/README.md

tests/                                  # property tests, plain CPython (no Rhino)
├── fixtures/                           # JSON inputs for the sort tests
└── test_*.py
```

## Build

Rebuild the native library after editing any `.cpp`. Every source compiles into
one shared library, and `native_bridge.py` checks that every function it expects
is there — a binary missing one fails at `load_dll()` with a clear error. It also
refuses a binary whose ABI version differs from its own; bump that number, in
the three places `abi_version.cpp` lists, whenever an exported signature changes.

Run these from `src/pica_core/native/`:

```
# Windows (x64 Native Tools Command Prompt)
cl /std:c++17 /O2 /LD /EHsc /MT sort_curves.cpp sort_points.cpp redistribute_arc_lengths.cpp build_turn_waypoints.cpp shatter_at_crossings.cpp point_in_curve.cpp coverage_path.cpp resample_on_lattice.cpp curve_spacing.cpp warp_points.cpp abi_version.cpp /Fe:pica_core.dll

# macOS
clang++ -std=c++17 -O2 -ffp-contract=off -shared -fPIC -pthread -arch x86_64 -arch arm64 -o pica_core.dylib *.cpp
lipo -archs pica_core.dylib         # expect: x86_64 arm64

# Linux
g++ -std=c++17 -O2 -ffp-contract=off -shared -fPIC -pthread -o pica_core.so *.cpp
```

`-ffp-contract=off` keeps the compiler from fusing `a * b + c` into one
rounding: clang does on arm64 by default, and the coverage path's results
then differ from Python's in the last bit. MSVC does not fuse by default.

On macOS both `-arch` flags are required: Rhino 8 runs natively on Apple
Silicon and on Intel, so a single-architecture build fails to load on the other.

The Python bridge picks the right binary for the platform. Only `.dll` and
`.dylib` are committed; Rhino does not run on Linux, so the `.so` is built only
in CI.

## Tests

Run on plain CPython — no Rhino needed. Needs a compiled binary for the current
platform (see Build):

```
pip install -r requirements-dev.txt
python -m pytest tests/
```

## CI

Every push rebuilds the native library from source and runs the tests on
Windows (MSVC), macOS (clang++, arm64) and Linux (g++). Linux is not a
deployment target; it is there as a third compiler, to catch code that only
happens to compile on the other two.

What CI does **not** check:

- **The committed `.dll` / `.dylib`.** CI builds its own, so a green run says
  nothing about whether the binaries in this repo are current. Rebuild and
  commit them whenever the C++ changes.
- **`rhino_utils/`, `gh/` and `gha/`.** They need Rhino; they are checked by
  hand.
- **Intel macOS.** GitHub no longer provides those runners; it is tested
  locally.

The reasons behind these choices are in
[docs/design-notes.md](docs/design-notes.md) (*CI and builds*).

## Watch out for

- **`redistribute_arc_lengths`'s `flat_pct` is a percent (0–100), not a
  fraction (0–1).** `100.0` keeps one density along the whole curve, `0.0`
  fades across all of it. Nothing checks the range, so `1.0` silently gives an
  almost fully graded curve instead of a uniform one.
- **`build_turn_waypoints` keeps each turn under `theta_max_deg` within each
  fillet, but not where the two fillets meet.** They are built independently,
  so with `step_len` large compared with the gap between the segments the
  junction can kink sharply (for example 62° at `theta_max_deg=30`). If you
  need a hard limit, check the gap before calling, or keep `step_len` well
  under it.

How fast each function is, and how it scales: [docs/benchmarks.md](docs/benchmarks.md).

## License

See [LICENSE](LICENSE). Vendors [nanoflann](https://github.com/jlblancoc/nanoflann)
(BSD 2-Clause) — see [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md).

The icons are not under the MIT License: all rights reserved, see
[src/gha/Resources/LICENSE](src/gha/Resources/LICENSE). A fork or other
software built from this code must use icons of its own.