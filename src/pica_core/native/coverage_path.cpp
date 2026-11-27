// coverage_path.cpp
// Native port of src/pica_core/coverage_path.py: one continuous path over
// a closed region. The Python module is the reference: every function here
// mirrors one there, under the same name, and the tests compare the two.
// Read the Python docstrings for why each step is the way it is; the comments
// here only note where the port has to take care to match.
//
// Three exports: coverage_hatch_region (decompose + fill_cells),
// coverage_plan (the whole path: travel graph, order, walks) and
// coverage_plan_outside (the same with every travel outside the region).
// Results come back through a handle, because their sizes are not known
// before the run: run, read each field, free.
//
// The port is in parts under coverage_path/, one stage each, in the
// Python module's order: common, decompose, fill, travel, router, order,
// outside.
// This file includes them, is their only includer, and holds what crosses
// the C boundary: the result handle and the exports.

#if defined(_WIN32)
    #define DLL_EXPORT __declspec(dllexport)
#else
    #define DLL_EXPORT __attribute__((visibility("default")))
#endif

#include "coverage_path/common.hpp"
#include "coverage_path/decompose.hpp"
#include "coverage_path/fill.hpp"
#include "coverage_path/travel.hpp"
#include "coverage_path/router.hpp"
#include "coverage_path/order.hpp"
#include "coverage_path/outside.hpp"

namespace {

// --- results -----------------------------------------------------------------

// Field numbers, shared with native_bridge.py and, later, the C# wrapper.
enum Field {
    F_CELL_COUNTS = 0,   // int, per cell: outline vertex count
    F_CELL_POINTS = 1,   // double, x y per outline vertex, cell after cell
    F_LINE_COUNTS = 2,   // int, per cell: fill line count
    F_LINE_POINTS = 3,   // double, x0 y0 x1 y1 per line (left end, right end)
    F_WALK_COUNTS = 4,   // int, 4 per cell: point count of each walk
    F_WALK_POINTS = 5,   // double, x y per point, walk after walk, cell after cell
    // coverage_plan only:
    F_ORDER = 6,         // int, cell then walk, per cell in the order filled
    F_PIECE_KINDS = 7,   // int, per piece: 0 fill, 1 travel
    F_PIECE_COUNTS = 8,  // int, per piece: point count
    F_PIECE_POINTS = 9,  // double, x y per point, piece after piece
    F_PIECE_VISIBLE = 10,  // double, per piece: travel no filling covers
    F_PIECE_PARTS = 11,  // int, per piece: how many visible parts it has (0 for a fill)
    F_PART_COUNTS = 12,  // int, per visible part: point count, piece after piece
    F_PART_POINTS = 13,  // double, x y per point, part after part
    // coverage_plan_outside only:
    F_SPLITS = 14,       // int, 4 per part of a split cell: its index in F_ORDER, cell, first line, line count
    F_STUCK = 15,        // double, only in the result of a CP_ERR_OUTSIDE or CP_ERR_UNREACHABLE: see outside.hpp
    F_COUNT = 16
};

struct Result {
    std::vector<int> ints[F_COUNT];
    std::vector<double> doubles[F_COUNT];
};

bool is_int_field(int f) {
    return f == F_CELL_COUNTS || f == F_LINE_COUNTS || f == F_WALK_COUNTS || f == F_ORDER ||
           f == F_PIECE_KINDS || f == F_PIECE_COUNTS || f == F_PIECE_PARTS || f == F_PART_COUNTS ||
           f == F_SPLITS;
}

void put(std::vector<double>& out, const Pt& p) {
    out.push_back(p.x);
    out.push_back(p.y);
}

Result* hatch_result(const Decomposition& dec, const std::vector<Fill>& fills) {
    Result* r = new Result();
    for (const Cell& c : dec.cells) {
        r->ints[F_CELL_COUNTS].push_back((int)c.outline.size());
        for (const Pt& p : c.outline)
            put(r->doubles[F_CELL_POINTS], p);
    }
    for (const Fill& f : fills) {
        r->ints[F_LINE_COUNTS].push_back((int)f.lines.size());
        for (const auto& ln : f.lines) {
            put(r->doubles[F_LINE_POINTS], ln.first);
            put(r->doubles[F_LINE_POINTS], ln.second);
        }
        for (int d = 0; d < 4; ++d) {
            r->ints[F_WALK_COUNTS].push_back((int)f.walks[d].size());
            for (const Pt& p : f.walks[d])
                put(r->doubles[F_WALK_POINTS], p);
        }
    }
    return r;
}

void add_plan(Result* r, const PlanOut& p) {
    for (const auto& o : p.order) {
        r->ints[F_ORDER].push_back(o.first);
        r->ints[F_ORDER].push_back(o.second);
    }
    for (const PlanPiece& pc : p.pieces) {
        r->ints[F_PIECE_KINDS].push_back(pc.kind);
        r->ints[F_PIECE_COUNTS].push_back((int)pc.points.size());
        for (const Pt& q : pc.points)
            put(r->doubles[F_PIECE_POINTS], q);
        r->doubles[F_PIECE_VISIBLE].push_back(pc.visible);
        r->ints[F_PIECE_PARTS].push_back((int)pc.visible_parts.size());
        for (const auto& part : pc.visible_parts) {
            r->ints[F_PART_COUNTS].push_back((int)part.size());
            for (const Pt& q : part)
                put(r->doubles[F_PART_POINTS], q);
        }
    }
    for (const auto& part : p.parts)
        r->ints[F_SPLITS].insert(r->ints[F_SPLITS].end(), part.begin(), part.end());
}

bool read_rings(const double* xy, const int* counts, int num_rings, std::vector<std::vector<Pt>>& rings) {
    if (xy == nullptr || counts == nullptr || num_rings < 1)
        return false;
    size_t at = 0;
    for (int i = 0; i < num_rings; ++i) {
        if (counts[i] < 0)
            return false;
        std::vector<Pt> ring;
        for (int k = 0; k < counts[i]; ++k, ++at)
            ring.push_back({xy[2 * at], xy[2 * at + 1]});
        rings.push_back(ring);
    }
    return true;
}

}  // namespace

extern "C" {

// Cut a region into monotone cells and hatch each: coverage_path.hatch_region.
//   ring_xy      x y of every ring vertex, ring after ring (2 * sum(ring_counts))
//   ring_counts  vertex count of each ring; a closing vertex repeated is fine
//   num_rings    at least 1; even-odd rule, so holes need no marking
//   spacing, angle (radians), phase, link (0 zig-zag, 1 one-way), tol
//   out_handle   receives the result, to read with coverage_result_* and
//                release with coverage_result_free; untouched on failure
// Returns CP_OK or a negative CP_ERR_* code.
DLL_EXPORT int coverage_hatch_region(const double* ring_xy, const int* ring_counts, int num_rings,
                                     double spacing, double angle, double phase, int link, double tol,
                                     void** out_handle) {
    if (out_handle == nullptr)
        return CP_ERR_BAD_ARGUMENT;
    try {
        std::vector<std::vector<Pt>> rings;
        if (!read_rings(ring_xy, ring_counts, num_rings, rings))
            return CP_ERR_BAD_ARGUMENT;
        Decomposition dec = decompose(rings, angle, tol);
        std::vector<Fill> fills = fill_cells(dec, spacing, phase, link, tol);
        *out_handle = hatch_result(dec, fills);
        return CP_OK;
    } catch (const Error& e) {
        return e.code;
    } catch (...) {
        return CP_ERR_INTERNAL;
    }
}

// The whole path over a region: coverage_path.plan after hatch_region.
// Arguments as coverage_hatch_region, plus
//   start  x y where the needle starts, or null to let the plan choose
//   kicks  restarts of the order search; see coverage_path.plan
// The result holds the hatch fields and the plan's.
DLL_EXPORT int coverage_plan(const double* ring_xy, const int* ring_counts, int num_rings,
                             double spacing, double angle, double phase, int link,
                             const double* start, int kicks, double tol, void** out_handle) {
    if (out_handle == nullptr)
        return CP_ERR_BAD_ARGUMENT;
    try {
        std::vector<std::vector<Pt>> rings;
        if (!read_rings(ring_xy, ring_counts, num_rings, rings))
            return CP_ERR_BAD_ARGUMENT;
        Decomposition dec = decompose(rings, angle, tol);
        std::vector<Fill> fills = fill_cells(dec, spacing, phase, link, tol);
        Pt s{0.0, 0.0};
        if (start)
            s = {start[0], start[1]};
        PlanOut p = plan(dec, fills, start ? &s : nullptr, kicks, tol);
        Result* r = hatch_result(dec, fills);
        add_plan(r, p);
        *out_handle = r;
        return CP_OK;
    } catch (const Error& e) {
        return e.code;
    } catch (...) {
        return CP_ERR_INTERNAL;
    }
}

// The whole path with every travel outside the region: coverage_path.
// plan_outside after decompose and fill_cells(grid_only=True), so every line
// lies on the grid. Arguments as coverage_plan, except
//   link          0 zig-zag or 1 one-way; 2 is refused, its seams lie off the grid
//   clearance     how far from the region a travel keeps, > 0
//   extend_angle  radians, |angle| < pi/2: turns each lead, see plan_outside
//   start         x y where the path starts, outside the region; not null
// The result holds the hatch fields and the plan's; F_SPLITS names the
// parts of cells split so that every cell can be reached. Unlike every other
// failure, CP_ERR_OUTSIDE and CP_ERR_UNREACHABLE do set out_handle: to a
// result holding only F_STUCK, which says where, to read and free as any.
//   CP_ERR_OUTSIDE      x0 y0 x1 y1 c: a travel no order found could avoid
//   CP_ERR_UNREACHABLE  x y c: a point in a cell no way into keeps the
//                       clearance
// c is a smaller clearance that plans, to three figures, or 0 if none was
// found: see coverage_path._workable_clearance.
DLL_EXPORT int coverage_plan_outside(const double* ring_xy, const int* ring_counts, int num_rings,
                                     double spacing, double angle, double phase, int link,
                                     double clearance, double extend_angle, const double* start,
                                     int kicks, double tol, void** out_handle) {
    if (out_handle == nullptr || start == nullptr)
        return CP_ERR_BAD_ARGUMENT;
    try {
        std::vector<std::vector<Pt>> rings;
        if (!read_rings(ring_xy, ring_counts, num_rings, rings))
            return CP_ERR_BAD_ARGUMENT;
        Decomposition dec = decompose(rings, angle, tol);
        std::vector<Fill> fills = fill_cells(dec, spacing, phase, link, tol, true);
        PlanOut p = plan_outside(dec, fills, clearance, extend_angle, Pt{start[0], start[1]}, kicks, tol);
        Result* r = hatch_result(dec, fills);
        add_plan(r, p);
        *out_handle = r;
        return CP_OK;
    } catch (const Stuck& e) {
        Result* r = new Result();
        r->doubles[F_STUCK] = e.at;
        *out_handle = r;
        return e.code;
    } catch (const Error& e) {
        return e.code;
    } catch (...) {
        return CP_ERR_INTERNAL;
    }
}

// Number of values in one field of a result: ints or doubles, as the field
// holds. -1 for a null handle or an unknown field.
DLL_EXPORT int coverage_result_size(const void* handle, int field) {
    if (handle == nullptr || field < 0 || field >= F_COUNT)
        return -1;
    const Result* r = static_cast<const Result*>(handle);
    return (int)(is_int_field(field) ? r->ints[field].size() : r->doubles[field].size());
}

// Copy an int field into out (capacity values). Returns the count copied, or
// -1 if the field is not an int field, the handle is null, or out is too small.
DLL_EXPORT int coverage_result_ints(const void* handle, int field, int* out, int capacity) {
    if (handle == nullptr || field < 0 || field >= F_COUNT || !is_int_field(field))
        return -1;
    const std::vector<int>& v = static_cast<const Result*>(handle)->ints[field];
    if ((int)v.size() > capacity || (out == nullptr && !v.empty()))
        return -1;
    std::copy(v.begin(), v.end(), out);
    return (int)v.size();
}

// As coverage_result_ints, for a double field.
DLL_EXPORT int coverage_result_doubles(const void* handle, int field, double* out, int capacity) {
    if (handle == nullptr || field < 0 || field >= F_COUNT || is_int_field(field))
        return -1;
    const std::vector<double>& v = static_cast<const Result*>(handle)->doubles[field];
    if ((int)v.size() > capacity || (out == nullptr && !v.empty()))
        return -1;
    std::copy(v.begin(), v.end(), out);
    return (int)v.size();
}

DLL_EXPORT void coverage_result_free(void* handle) {
    delete static_cast<Result*>(handle);
}

}  // extern "C"
