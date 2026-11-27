// coverage_path/common.hpp
// Part of coverage_path.cpp, which includes the parts in order and is
// the only file that does: hence the anonymous namespace.
// Points, rows and status codes, used by every part.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <new>
#include <set>
#include <tuple>
#include <unordered_map>
#include <vector>

// sin and cos each called alone, as Python's math does. Called side by side,
// clang fuses them into __sincos_stret, which on macOS arm64 can differ from
// sin and cos in the last bit; a call it cannot see into stops the fusion.
#if defined(_MSC_VER)
#define PICA_NOINLINE __declspec(noinline)
#else
#define PICA_NOINLINE __attribute__((noinline))
#endif
static PICA_NOINLINE double sin_alone(double a) { return std::sin(a); }
static PICA_NOINLINE double cos_alone(double a) { return std::cos(a); }

namespace {

// --- status codes ------------------------------------------------------------
// Negative: nothing was produced. The Python bridge maps each to the
// ValueError message the pure-Python module raises for the same input.
const int CP_OK = 0;
const int CP_ERR_BAD_ARGUMENT = -1;    // null pointer, no rings, bad count
const int CP_ERR_NEGATIVE_TOL = -2;    // "tol cannot be negative"
const int CP_ERR_RING_TOO_SHORT = -3;  // "a ring needs at least three distinct vertices"
const int CP_ERR_NO_HEIGHT = -4;       // "the region has no height along the sweep direction"
const int CP_ERR_ODD_CROSSINGS = -5;   // "a scanline crossed the boundary an odd number of times..."
const int CP_ERR_SPACING = -6;         // "spacing must be greater than 0"
const int CP_ERR_LINK = -7;            // "link must be ZIGZAG (0), ONE_WAY (1) or ONE_WAY_SEAMS (2)"
const int CP_ERR_GRID_SEAMS = -10;     // "ONE_WAY_SEAMS lays its seams off the grid, which grid_only refuses"
const int CP_ERR_INTERNAL = -99;       // out of memory or an unexpected failure

const int ZIGZAG = 0, ONE_WAY = 1, ONE_WAY_SEAMS = 2;

struct Pt {
    double x, y;
};

inline bool operator==(const Pt& a, const Pt& b) { return a.x == b.x && a.y == b.y; }
inline bool operator!=(const Pt& a, const Pt& b) { return !(a == b); }

struct Row {
    double y, xl, xr;
};

struct Error {
    int code;
};

inline Pt rotate(const Pt& p, double c, double s) {
    return {c * p.x - s * p.y, s * p.x + c * p.y};
}

// sqrt, not std::hypot: sqrt is correctly rounded everywhere, hypot is not,
// and this must match coverage_path.py's _norm to the last bit.
inline double norm(double dx, double dy) { return std::sqrt(dx * dx + dy * dy); }

inline double dist(const Pt& a, const Pt& b) { return norm(a.x - b.x, a.y - b.y); }

inline bool same(const Pt& a, const Pt& b, double tol) { return dist(a, b) <= tol; }

bool on_segment(const Pt& p, const Pt& a, const Pt& b, double tol) {
    double dx = b.x - a.x, dy = b.y - a.y;
    double L2 = dx * dx + dy * dy;
    if (L2 == 0.0)
        return same(p, a, tol);
    double t = std::min(std::max(((p.x - a.x) * dx + (p.y - a.y) * dy) / L2, 0.0), 1.0);
    return same(p, {a.x + t * dx, a.y + t * dy}, tol);
}

// Append corner v unless it is within tol of the last point or of next.
inline void add_corner(std::vector<Pt>& pts, const Pt& v, const Pt& next, double tol) {
    if (!same(v, pts.back(), tol) && !same(v, next, tol))
        pts.push_back(v);
}

}  // namespace
