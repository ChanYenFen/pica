// curve_spacing.cpp
// Native port of src/pica_core/curve_spacing.py: how far each point along
// polyline A is from polyline B, in a straight line, one way. The Python
// module is the reference and its docstrings say why each step is the way it
// is; every function here mirrors one there under the same name, and the
// arithmetic follows it operation for operation so the two agree to the bit.
//
// Brute force: every sample against every segment of B.

#include <algorithm>
#include <cmath>
#include <vector>

#if defined(_WIN32)
    #define DLL_EXPORT __declspec(dllexport)
#else
    #define DLL_EXPORT __attribute__((visibility("default")))
#endif

namespace {

// Negative: nothing was written. geometry_utils.py maps each to the
// ValueError the Python module raises for the same input; PicaCore.cs maps
// them to the component's messages.
const int CS_OK = 0;
const int CS_ERR_BAD_ARGUMENT = -1;      // null buffer, negative count or capacity
const int CS_ERR_A_TOO_FEW = -2;         // "A needs at least 2 points"
const int CS_ERR_B_TOO_FEW = -3;         // "B needs at least 2 points"
const int CS_ERR_A_NOT_FINITE = -4;      // "A has a coordinate that is not a finite number"
const int CS_ERR_B_NOT_FINITE = -5;      // "B has a coordinate that is not a finite number"
const int CS_ERR_STEP = -6;              // "step must be a finite number greater than 0"
const int CS_ERR_MAX_SPACING = -7;       // "max_spacing must be a finite number greater than 0"
const int CS_ERR_A_NO_LENGTH = -8;       // "A has no length: all its points coincide"
const int CS_ERR_TOO_MANY_SAMPLES = -9;  // more than MAX_SAMPLES samples
const int CS_ERR_INTERNAL = -99;

// Both as in curve_spacing.py, which says why.
const double COUNT_SNAP = 1e-9;
const int MAX_SAMPLES = 1000000;

struct P3 {
    double x, y, z;
};

double dist2(const P3& p, const P3& q) {
    double dx = p.x - q.x, dy = p.y - q.y, dz = p.z - q.z;
    return dx * dx + dy * dy + dz * dz;
}

P3 closest_point_on_segment(const P3& p, const P3& a, const P3& b) {
    double dx = b.x - a.x, dy = b.y - a.y, dz = b.z - a.z;
    double dd = dx * dx + dy * dy + dz * dz;
    if (dd == 0.0)
        return a;
    double t = ((p.x - a.x) * dx + (p.y - a.y) * dy + (p.z - a.z) * dz) / dd;
    if (t <= 0.0)
        return a;
    if (t >= 1.0)
        return b;
    return {a.x + t * dx, a.y + t * dy, a.z + t * dz};
}

// _points: two or more, all finite.
int read_points(const double* flat, int n, int too_few, int not_finite, std::vector<P3>& out) {
    if (n < 2)
        return too_few;
    for (int i = 0; i < 3 * n; ++i)
        if (!std::isfinite(flat[i]))
            return not_finite;
    out.resize(n);
    for (int i = 0; i < n; ++i)
        out[i] = {flat[3 * i], flat[3 * i + 1], flat[3 * i + 2]};
    return CS_OK;
}

bool positive(double v) {
    return std::isfinite(v) && v > 0.0;
}

// sample_by_arc_length, in two halves: how many samples, then where.
struct ArcLength {
    std::vector<double> lengths, cum;
    double total = 0.0;
    int n = 0;  // intervals; n + 1 samples
};

int count_samples(const std::vector<P3>& points, double step, ArcLength& arc) {
    size_t m = points.size() - 1;
    arc.lengths.resize(m);
    arc.cum.assign(1, 0.0);
    for (size_t i = 0; i < m; ++i) {
        arc.lengths[i] = std::sqrt(dist2(points[i], points[i + 1]));
        arc.cum.push_back(arc.cum.back() + arc.lengths[i]);
    }
    arc.total = arc.cum.back();
    if (arc.total == 0.0)
        return CS_ERR_A_NO_LENGTH;
    double ratio = arc.total / step;
    if (!(ratio < MAX_SAMPLES))  // also infinity
        return CS_ERR_TOO_MANY_SAMPLES;
    double n = std::max(1.0, std::ceil(ratio - ratio * COUNT_SNAP));
    if (n + 1.0 > MAX_SAMPLES)
        return CS_ERR_TOO_MANY_SAMPLES;
    arc.n = (int)n;
    return CS_OK;
}

std::vector<P3> place_samples(const std::vector<P3>& points, const ArcLength& arc) {
    double interval = arc.total / arc.n;
    std::vector<P3> samples;
    samples.reserve((size_t)arc.n + 1);
    samples.push_back(points.front());
    size_t j = 0, last = arc.lengths.size() - 1;
    for (int k = 1; k < arc.n; ++k) {
        double s = k * interval;
        while (j < last && arc.cum[j + 1] < s)
            ++j;
        double t = arc.lengths[j] > 0.0 ? (s - arc.cum[j]) / arc.lengths[j] : 0.0;
        t = std::min(std::max(t, 0.0), 1.0);
        const P3& a = points[j];
        const P3& b = points[j + 1];
        samples.push_back({a.x + t * (b.x - a.x), a.y + t * (b.y - a.y), a.z + t * (b.z - a.z)});
    }
    samples.push_back(points.back());
    return samples;
}

}  // namespace

extern "C" {

// How far each point along polyline A is from polyline B.
//
// Inputs (read-only):
//   a, num_a      A's vertices, x y z each: 3 * num_a doubles. Two or more.
//   b, num_b      B's, likewise. Segments of zero length are allowed.
//   step          longest interval between samples along A, > 0
//   max_spacing   largest spacing allowed, > 0
//
// Outputs (caller-allocated, room for out_capacity samples each):
//   out_samples    3 per sample: the points along A, first and last included
//   out_closest    3 per sample: the nearest point of B to each
//   out_distances  1 per sample: straight-line distance to it
//   out_over       1 per sample: 1 where the distance is over max_spacing
//   out_summary    3: min, max and mean distance
//   out_count      receives the number of samples REQUIRED. Above
//                  out_capacity nothing else was written, and the buffers
//                  may be null: call once with out_capacity 0 to learn the
//                  count, then again with that much room.
//
// Returns CS_OK or a negative CS_ERR_* code, when nothing was written.
DLL_EXPORT int curve_spacing(const double* a, int num_a, const double* b, int num_b,
                             double step, double max_spacing,
                             double* out_samples, double* out_closest, double* out_distances,
                             int* out_over, double* out_summary,
                             int out_capacity, int* out_count) {
    if (out_count == nullptr || num_a < 0 || num_b < 0 || out_capacity < 0 ||
        (num_a > 0 && a == nullptr) || (num_b > 0 && b == nullptr))
        return CS_ERR_BAD_ARGUMENT;
    try {
        std::vector<P3> pa, pb;
        int err = read_points(a, num_a, CS_ERR_A_TOO_FEW, CS_ERR_A_NOT_FINITE, pa);
        if (err != CS_OK)
            return err;
        err = read_points(b, num_b, CS_ERR_B_TOO_FEW, CS_ERR_B_NOT_FINITE, pb);
        if (err != CS_OK)
            return err;
        if (!positive(step))
            return CS_ERR_STEP;
        if (!positive(max_spacing))
            return CS_ERR_MAX_SPACING;

        ArcLength arc;
        err = count_samples(pa, step, arc);
        if (err != CS_OK)
            return err;
        int count = arc.n + 1;
        *out_count = count;
        if (count > out_capacity)
            return CS_OK;
        if (!out_samples || !out_closest || !out_distances || !out_over || !out_summary)
            return CS_ERR_BAD_ARGUMENT;

        std::vector<P3> samples = place_samples(pa, arc);
        double lo = 0.0, hi = 0.0, total = 0.0;
        for (int k = 0; k < count; ++k) {
            const P3& p = samples[k];
            P3 best = closest_point_on_segment(p, pb[0], pb[1]);
            double best_d2 = dist2(p, best);
            for (size_t i = 1; i + 1 < pb.size(); ++i) {
                P3 q = closest_point_on_segment(p, pb[i], pb[i + 1]);
                double d2 = dist2(p, q);
                if (d2 < best_d2) {
                    best = q;
                    best_d2 = d2;
                }
            }
            double d = std::sqrt(best_d2);
            out_samples[3 * k] = p.x;
            out_samples[3 * k + 1] = p.y;
            out_samples[3 * k + 2] = p.z;
            out_closest[3 * k] = best.x;
            out_closest[3 * k + 1] = best.y;
            out_closest[3 * k + 2] = best.z;
            out_distances[k] = d;
            out_over[k] = d > max_spacing ? 1 : 0;
            if (k == 0 || d < lo)
                lo = d;
            if (k == 0 || d > hi)
                hi = d;
            total += d;
        }
        out_summary[0] = lo;
        out_summary[1] = hi;
        out_summary[2] = total / count;
        return CS_OK;
    } catch (...) {
        return CS_ERR_INTERNAL;
    }
}

}  // extern "C"
