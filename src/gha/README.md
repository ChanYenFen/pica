# Pica for Grasshopper

A Rhino 8 Grasshopper plug-in. It P/Invokes the same native library the Python
bridge uses, but does not go *through* that bridge — no Python is involved at
runtime. It carries its own version number and compatibility promises, and is
released separately from the library itself.

Installed, it is two files dropped into `Grasshopper/Libraries`:

| Windows | macOS |
|---|---|
| `Pica.gha` + `pica_core.dll` | `Pica.gha` + `pica_core.dylib` |

Rhino 8 only. On Windows, Rhino must run on .NET Core, which is the default. If
it was switched to .NET Framework with `SetDotNetRuntime`, the plugin will not load.

## Components

Five tabs under **Pica**. `Division`, `Sequence` and `Path` are the stages
a job runs through — cut the geometry into pieces, order them, then join them
into one path. A component goes in the tab of what it hands on: pieces, an
order, or a path. Hatch Region stays in `Division` although it links each
cell's lines, since it does not order the cells or join them; Plan Coverage
does all three and hands on a path. Resample On Lattice is in `Path` for
the same reason: it takes a planned path and hands on its points, already
in order.
`Analysis` sits beside them rather than in them: it answers questions about
geometry instead of changing it. `Transform` sits beside them too: it moves
geometry as it is, into another shape or size, and hands it on neither cut,
ordered nor joined.

| Component | Tab | Inputs | Outputs |
|---|---|---|---|
| Divide Curves (`DivCrv`) | Division | `C` curves · `S` segment length (one value, or one per curve) · `J` join ends (default true) · `O` overlap (default false) · `OL` overlap length | `P` division points, one branch per curve · `S` continuous arc length · `C` indices of the segment joints |
| Redistribute Arc Lengths (`Redist`) | Division | `S` arc lengths, one curve per branch · `lo` smallest step (> 0) · `hi` largest step · `M` mode (0 dense centre, 1 dense ends) · `F` flat percent · `C` corners to keep exactly | `S` respaced arc lengths |
| Sample Curve Points (`SampleCrv`) | Division | `C` one curve per branch of `S` · `S` arc-length positions | `P` points on each curve |
| Shatter Crossings (`ShatterX`) | Division | `C` polylines, one branch at a time · `D` gap · `T` touch tolerance (default 0, exact only) · `X` also cut self-crossings (default false) · `P` plane (default: world XY) | `S` surviving pieces · `N` pieces per input curve |
| Hatch Region (`Hatch`) | Division | `C` closed curves, one region · `S` spacing · `A` angle in degrees · `Ph` phase · `L` link (0 zig-zag, 1 one-way, 2 one-way with seam lines) · `D` direction (0–3) · `Pl` plane · ⊕ `Ct` chord tolerance | `C` cells · `L` lines, one branch per cell · `P` one path per cell |
| Hatch Along (`HatchAl`) | Division | `C` closed curves, one region · `FC` fill curves, open, in order across the region · `R` reach (default 0) · `D` direction (0–3) · `Pl` plane · ⊕ `Ct` chord tolerance | `C` cells · `L` lines, one branch per cell · `P` one path per cell |
| Point In Curve (`PtInCrv`) | Analysis | `C` one closed curve · `P` points · `Pl` plane (default: world XY) · `T` boundary tolerance (default 0, exact only) · `Ct` chord tolerance (default 0, takes the document's) | `R` 0 outside / 1 on the boundary / 2 inside · `P'` each point dropped onto the plane, as Rhino's own `P'` |
| Point In Curves (`PtInCrvs`) | Analysis | `C` closed curves · `P` points · `Pl` plane · `T` boundary tolerance · `Ct` chord tolerance, all as above | `R` as above · `I` index in `C` of the first curve containing the point, or -1 · `P'` as above |
| Curve Spacing (`CrvSpace`) | Analysis | `A` the polyline sampled · `B` the polyline measured to (both must already be polylines) · `St` step along A (> 0) · `MS` max spacing (> 0) | `P` samples along A, both ends included · `Cp` the nearest point of B to each · `D` straight-line distance, A to B only · `X` true where `D` is over `MS` · `Min` · `Max` · `Mean` |
| Warp Points (`Warp`) | Transform | `S` control points where they are · `T` where each goes, same count and order · `P` points to warp · `D` dim (default 3: all of space; 2: over `Pl`, the targets may leave it) · `Pl` plane for dim 2 (default: world XY) | `W` the warped points, same order, null where `P` held a null |
| Sort Curves (`SortCrv`) | Sequence | `C` curves · `S` start (optional, default: origin) · `T` output travel (default false) · `F` allow reversal (default true; false keeps every curve's direction and skips 2-opt) | `C` sorted curves, reversals applied · `i` input indices · `R` reversed · `D` travel per branch · `T` travel lines (only when input `T` is true) |
| Sort Points (`SortPt`) | Sequence | `P` points · `S` start (optional, default: origin) · `Ct` continuous (default true; each branch starts where the last ended) | `P` sorted points · `i` input indices · `D` travel per branch |
| Build Waypoints (`Wp`) | Path | `C` curves in travel order | `W` two points per move — the end of one curve, the start of the next — one branch per move, branch k leaving curve k |
| Build Turn Waypoints (`Turn`) | Path | `P` points, one branch per turn · `A` max angle in degrees (default 30) · `St` fillet step (> 0) · `E` extend past each end · `Pl` plane (default: world XY) | `W` waypoints through the turn |
| Plan Coverage (`Cover`) | Path | `C` closed curves, one region · `S` spacing · `A` angle in degrees · `Ph` phase · `L` link, as Hatch Region · `St` start (optional) · `Pl` plane · ⊕ `K` kicks (default 0) · ⊕ `Ct` chord tolerance | `P` the whole path · `F` fills in order · `T` travels, travel k into fill k (null where none) · `V` the visible stretches of travel · `Cv` coverage, for Resample On Lattice |
| Plan Coverage Outside (`CoverOut`) | Path | `C` · `S` · `A` · `Ph` · `Pl` as Plan Coverage · `L` link, 0 or 1 (2 is refused, its seams are off the grid) · `St` start, outside the region (default: the plane's origin) · `Cl` clearance (> 0) · `EA` extend angle in degrees (default 0) · ⊕ `K` kicks · ⊕ `Ct` chord tolerance | `P` the whole path · `F` fills in order, a cell filled in parts giving one per part · `T` travels, travel k into fill k · `Cv` coverage, for Resample On Lattice |
| Plan Coverage Along (`CoverAl`) | Path | `C` · `FC` · `R` as Hatch Along · `St` start (optional) · `Pl` plane · ⊕ `K` kicks (default 0) · ⊕ `Ct` chord tolerance | `P` · `F` · `T` · `V` as Plan Coverage |
| Plan Coverage Outside Along (`CoverOutAl`) | Path | `C` · `FC` · `R` · `St` · `Pl` as Plan Coverage Along, `St` outside the region (default: the plane's origin) · `Cl` clearance (> 0) · `EA` extend angle in degrees (default 0) · ⊕ `K` kicks · ⊕ `Ct` chord tolerance | `P` · `F` · `T` as Plan Coverage Outside |
| Resample On Lattice (`ResampleLat`) | Path | `Cv` the coverage of Plan Coverage or Plan Coverage Outside (its path, spacing, angle and plane; the along ones have none) · `St` step along a row · `F` free step along a travel (default 0, takes `St`) · `M` min step (default 0, takes the spacing; negative keeps every point), also how close a row's point may stand to the row's end · ⊕ `Sg` stagger (default 4) | `P` points in order · `L` one polyline through them |

On the two sorts, `D` is per branch and includes the move *into* that branch —
from `S` for the first, from the previous branch's last item for the rest — so
summing the branches gives the whole journey. `i` always refers to positions in
the original input, within the item's own branch.

Inputs marked ⊕ are hidden until added: zoom in on the component and press
the ⊕ under its last input. Absent, they take their default. They replace a
right-click menu, which this cross-platform build cannot use, and unlike a menu
they can be wired. `Cv` carries Plan Coverage's path together with its
spacing, angle, phase and plane to Resample On Lattice, so the lattice cannot
disagree with the lines it resamples.

`Redistribute Arc Lengths` and `Sample Curve Points` are the two halves of one
job: the first decides where the positions go, the second turns them back into
points. `Divide Curves` feeds both.

## Runtime messages

Grasshopper solves on the UI thread, so a busy Rhino and a crashed one look
alike. Every component reports through GH's message levels rather than throwing.

| Level | Situation |
|---|---|
| 🔴 Error | Native library failed to load — wrong platform or architecture; the message names what it detected |
| 🔴 Error | The native call threw (`DllNotFound`, `EntryPointNotFound`, `BadImageFormat`) — same cause, caught later |
| 🟡 Warning | Null or degenerate items skipped; the message names their input indices |
| ⚪ Remark | `n` above the largest measured input — still runs, timing up there is simply untested |
| ⚪ Remark | Empty input list |
| ⚪ Remark | An input with no default left unconnected (Spacing, Clearance, Step); the message names it |

Only the load failures stop the component. The size note is a disclosure, not a
cap, which is why it is a Remark: nothing is wrong, the input has just left the
range anyone has numbers for.

Only the two sorts carry that Remark, and each threshold is that component's
largest measured input, nothing more: **50,000 for Sort Curves** (2.62 s) and
**64,000 for Sort Points** (1.50 s). Both prune their 2-opt to the candidates
that could shorten the tour, so both are quick at every size anyone has
measured, and above these numbers the honest statement is "untested", not
"slow".

The others have no such number because nothing has been committed to
`benchmarks/results/` for them, and a threshold that was never measured would
be worth less than none.

The thresholds used to mean something else. They marked where an exhaustive
O(n²) pass stopped feeling instant — 16,000 for points, where that pass took
11.94 s and 64,000 took 248.68 s. Pruning moved 64,000 points to 1.50 s, which
left those numbers marking nothing, and left an orange bubble firing on work
that finishes before the mouse button comes up.

## Development

For working on the plug-in, not for installing it. Needs .NET SDK 7 or later
(8 builds `net7.0` fine):

```
dotnet build src/gha/Pica.csproj -c Release
```

Output in `bin/Release/net7.0/` (plain `dotnet build` → `bin/Debug/net7.0/`):
the `.gha` plus the dev binary from `src/pica_core/native/`. Release builds
must point elsewhere: `-p:PicaNativeDir=<dir with the CI-built library>/`.

On Windows the `Rhino 8 (Windows)` launch profile runs Rhino against the build
output directly, installing nothing. No macOS profile yet, so copy both files
into `Libraries`:

```
# Windows
%APPDATA%\Grasshopper\Libraries
# macOS
~/Library/Application Support/McNeel/Rhinoceros/8.0/Plug-ins/Grasshopper (b45a29b1-4343-4035-989e-044e8580d9cf)/Libraries
```

**Then fully quit and relaunch Rhino.** Grasshopper scans `Libraries` only at
startup; closing the Grasshopper window is not enough. Same for every rebuild.

Milestone check: drag **Sort Curves** on, connect curves, confirm `C` is
reordered, `i` is a permutation, and `D` is no larger than the input order's.

## Two contracts

- **Component GUIDs are permanent.** Saved `.gh` files find components by them.
- **New ports go at the end.** Grasshopper saves wires by port index, so inserting
  a port in the middle rewires every existing file.

## Not done yet

Release gates, none of which exist yet: a CI job that builds the native library
and the `.gha` together; a `lipo` check that the macOS binary has both x86_64 and
arm64; `THIRD_PARTY_LICENSES.md` inside the package; a Yak manifest and store
page that say Rhino 7 is not supported; measured n → time figures to publish.

Every core module now has a component. Anything else outstanding lives in
*Future directions → Still open* in [../../docs/design-notes.md](../../docs/design-notes.md)
and is deliberately not repeated here — this file said "two of the library's
four modules ship here" while seven did, which is what a second copy of a todo
list does.

One thing that is only true of the package, so it belongs here: every component
has artwork; the library's own icon, `pica.png`, is being redrawn and is absent
until then. A new one may ship without — `Icons.Load` returns null for a
missing PNG and Grasshopper draws its default icon — and dropping the PNG into
`Resources/` later is all it takes, since the csproj embeds that folder by
wildcard. The same silence hides a misnamed file: the name must be the one in
`Icons.cs` exactly, and a PNG exported under another name simply never shows.
