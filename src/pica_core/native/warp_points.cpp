// warp_points.cpp
// Native port of src/pica_core/warp_points.py: moves points by the thin-plate
// spline through paired control points, in space (dim 3) or over a plane
// (dim 2). The Python module is the reference and its docstrings say why each
// step is the way it is; every function here mirrors one there under the same
// name, and the arithmetic follows it operation for operation so the two
// agree to the bit.

#include <cmath>
#include <vector>

#if defined(_WIN32)
    #define DLL_EXPORT __declspec(dllexport)
#else
    #define DLL_EXPORT __attribute__((visibility("default")))
#endif

namespace {

// Negative: nothing was written to out_points. geometry_utils.py maps each to
// the ValueError the Python module raises for the same input; PicaCore.cs
// maps them to the component's messages. Where a message names points or a
// distance, out_detail carries them.
const int WP_OK = 0;
const int WP_ERR_BAD_ARGUMENT = -1;        // null buffer, negative count
const int WP_ERR_DIM = -2;                 // "dim must be 2 or 3"
const int WP_ERR_SOURCE_NOT_FINITE = -3;   // "source has a coordinate that is not a finite number"
const int WP_ERR_TARGET_NOT_FINITE = -4;   // "target has ..."
const int WP_ERR_POINTS_NOT_FINITE = -5;   // "points has ..."
const int WP_ERR_PLANE_NOT_FINITE = -6;    // "plane has a number that is not finite"
const int WP_ERR_PLANE_X_AXIS = -7;        // "the plane's x axis has no length"
const int WP_ERR_PLANE_PARALLEL = -8;      // "the plane's axes are parallel, ..."
const int WP_ERR_MISMATCHED = -9;          // source and target counts differ
const int WP_ERR_TOO_FEW = -10;            // fewer than dim + 1 control points
const int WP_ERR_COINCIDE = -11;           // detail: the two source points
const int WP_ERR_ON_A_LINE = -12;          // "the source points all lie on one line, ..."
const int WP_ERR_ON_A_PLANE = -13;         // "the source points all lie on one plane, ..."
const int WP_ERR_SINGULAR = -14;           // "... the system is singular"
const int WP_ERR_MISSED = -15;             // detail: the control point, and by how much
const int WP_ERR_NOT_FINITE_RESULT = -16;  // "the warped points are not all finite numbers: ..."
const int WP_ERR_INTERNAL = -99;

// Both as in warp_points.py, which says why.
const double DEGENERATE_TOL = 1e-9;
const double FIT_TOL = 1e-9;

typedef std::vector<double> Vec;

struct Failure {
    int status;
    double detail[3];
};

[[noreturn]] void fail(int status, double a = 0.0, double b = 0.0, double c = 0.0) {
    throw Failure{status, {a, b, c}};
}

double dist2(const Vec& p, const Vec& q, int dim) {
    double d2 = 0.0;
    for (int k = 0; k < dim; ++k) {
        double dk = p[k] - q[k];
        d2 += dk * dk;
    }
    return d2;
}

double kernel(double d2, int dim) {
    if (dim == 3)
        return std::sqrt(d2);
    if (d2 == 0.0)
        return 0.0;
    return 0.5 * d2 * std::log(d2);
}

bool all_finite(const double* v, int count) {
    for (int i = 0; i < count; ++i)
        if (!std::isfinite(v[i]))
            return false;
    return true;
}

// _frame: the control points' centroid, and their greatest distance from it.
void frame(const std::vector<Vec>& src, int dim, Vec& centre, double& scale) {
    centre.assign(dim, 0.0);
    for (int k = 0; k < dim; ++k) {
        double s = 0.0;
        for (const Vec& p : src)
            s += p[k];
        centre[k] = s / (double)src.size();
    }
    double reach2 = 0.0;
    for (const Vec& p : src) {
        double d2 = dist2(p, centre, dim);
        if (d2 > reach2)
            reach2 = d2;
    }
    scale = std::sqrt(reach2);
}

void check_distinct(const std::vector<Vec>& s, int dim) {
    for (size_t i = 0; i < s.size(); ++i)
        for (size_t j = i + 1; j < s.size(); ++j)
            if (std::sqrt(dist2(s[i], s[j], dim)) < DEGENERATE_TOL)
                fail(WP_ERR_COINCIDE, (double)i, (double)j);
}

// _farthest: index of the largest value, the first if several tie.
size_t farthest(const Vec& values, double& best) {
    best = values[0];
    size_t at = 0;
    for (size_t i = 1; i < values.size(); ++i)
        if (values[i] > best) {
            best = values[i];
            at = i;
        }
    return at;
}

void check_not_flat(const std::vector<Vec>& s, int dim) {
    const Vec& p0 = s[0];
    const Vec zero(dim, 0.0);
    std::vector<Vec> offsets;
    for (const Vec& p : s) {
        Vec d(dim);
        for (int k = 0; k < dim; ++k)
            d[k] = p[k] - p0[k];
        offsets.push_back(d);
    }

    Vec lengths;
    for (const Vec& d : offsets)
        lengths.push_back(dist2(d, zero, dim));
    double ignored;
    size_t i1 = farthest(lengths, ignored);
    double length = std::sqrt(dist2(offsets[i1], zero, dim));
    Vec u(dim);
    for (int k = 0; k < dim; ++k)
        u[k] = offsets[i1][k] / length;

    std::vector<Vec> perp;
    for (const Vec& d : offsets) {
        double along = 0.0;
        for (int k = 0; k < dim; ++k)
            along += d[k] * u[k];
        Vec q(dim);
        for (int k = 0; k < dim; ++k)
            q[k] = d[k] - along * u[k];
        perp.push_back(q);
    }
    Vec off;
    for (const Vec& q : perp)
        off.push_back(dist2(q, zero, dim));
    double d2_line;
    size_t i2 = farthest(off, d2_line);
    if (std::sqrt(d2_line) < DEGENERATE_TOL)
        fail(WP_ERR_ON_A_LINE);
    if (dim == 2)
        return;

    double width = std::sqrt(d2_line);
    Vec v(3);
    for (int k = 0; k < 3; ++k)
        v[k] = perp[i2][k] / width;
    double normal[3] = {u[1] * v[2] - u[2] * v[1],
                        u[2] * v[0] - u[0] * v[2],
                        u[0] * v[1] - u[1] * v[0]};
    Vec heights;
    for (const Vec& d : offsets) {
        double h = d[0] * normal[0] + d[1] * normal[1] + d[2] * normal[2];
        heights.push_back(std::fabs(h));
    }
    double height;
    farthest(heights, height);
    if (height < DEGENERATE_TOL)
        fail(WP_ERR_ON_A_PLANE);
}

// _solve: x with m x = rhs, by Gaussian elimination with partial pivoting.
std::vector<Vec> solve(std::vector<Vec> m, const std::vector<Vec>& rhs) {
    size_t n = m.size(), cols = rhs[0].size();
    std::vector<Vec>& a = m;
    for (size_t i = 0; i < n; ++i)
        a[i].insert(a[i].end(), rhs[i].begin(), rhs[i].end());
    for (size_t k = 0; k < n; ++k) {
        size_t piv = k;
        double best = std::fabs(a[k][k]);
        for (size_t r = k + 1; r < n; ++r) {
            double v = std::fabs(a[r][k]);
            if (v > best) {
                piv = r;
                best = v;
            }
        }
        if (best == 0.0)
            fail(WP_ERR_SINGULAR);
        if (piv != k)
            std::swap(a[k], a[piv]);
        const Vec& top = a[k];
        double p = top[k];
        for (size_t r = k + 1; r < n; ++r) {
            Vec& row = a[r];
            double f = row[k] / p;
            if (f != 0.0)
                for (size_t c = k + 1; c < n + cols; ++c)
                    row[c] -= f * top[c];
        }
    }
    std::vector<Vec> x(n, Vec(cols, 0.0));
    for (size_t kk = n; kk-- > 0;) {
        const Vec& row = a[kk];
        for (size_t c = 0; c < cols; ++c) {
            double s = row[n + c];
            for (size_t j = kk + 1; j < n; ++j)
                s -= row[j] * x[j][c];
            x[kk][c] = s / row[kk];
        }
    }
    return x;
}

// _Fit: the solved warp, in scaled coordinates.
struct Fit {
    std::vector<Vec> s, w, a;
    Vec a0;
    int dim = 0;
    size_t cols = 0;

    Fit(const std::vector<Vec>& s_, const std::vector<Vec>& t, int dim_) : s(s_), dim(dim_) {
        size_t n = s.size();
        cols = t[0].size();
        size_t size = n + dim + 1;
        std::vector<Vec> m(size, Vec(size, 0.0));
        std::vector<Vec> rhs(size, Vec(cols, 0.0));
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < n; ++j)
                m[i][j] = kernel(dist2(s[i], s[j], dim), dim);
            m[i][n] = 1.0;
            m[n][i] = 1.0;
            for (int k = 0; k < dim; ++k) {
                m[i][n + 1 + k] = s[i][k];
                m[n + 1 + k][i] = s[i][k];
            }
            rhs[i] = t[i];
        }
        std::vector<Vec> x = solve(m, rhs);
        w.assign(x.begin(), x.begin() + n);
        a0 = x[n];
        a.assign(x.begin() + n + 1, x.end());
    }

    Vec operator()(const Vec& p) const {
        Vec u;
        u.reserve(s.size());
        for (const Vec& q : s)
            u.push_back(kernel(dist2(p, q, dim), dim));
        Vec out(cols);
        for (size_t c = 0; c < cols; ++c) {
            double v = a0[c];
            for (int k = 0; k < dim; ++k)
                v += a[k][c] * p[k];
            for (size_t i = 0; i < u.size(); ++i)
                v += w[i][c] * u[i];
            out[c] = v;
        }
        return out;
    }
};

double dot(const double* a, const double* b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

// _frame_of_plane: origin, x axis, y axis and normal, unit and square.
void frame_of_plane(const double* v, double origin[3], double e1[3], double e2[3], double normal[3]) {
    if (!all_finite(v, 9))
        fail(WP_ERR_PLANE_NOT_FINITE);
    const double* xa = v + 3;
    const double* ya = v + 6;
    for (int k = 0; k < 3; ++k)
        origin[k] = v[k];
    double lx = std::sqrt(dot(xa, xa));
    if (lx == 0.0)
        fail(WP_ERR_PLANE_X_AXIS);
    for (int k = 0; k < 3; ++k)
        e1[k] = xa[k] / lx;
    double along = dot(ya, e1);
    double y2[3];
    for (int k = 0; k < 3; ++k)
        y2[k] = ya[k] - along * e1[k];
    double ly = std::sqrt(dot(y2, y2));
    if (!(ly > DEGENERATE_TOL * std::sqrt(dot(ya, ya))))
        fail(WP_ERR_PLANE_PARALLEL);
    for (int k = 0; k < 3; ++k)
        e2[k] = y2[k] / ly;
    normal[0] = e1[1] * e2[2] - e1[2] * e2[1];
    normal[1] = e1[2] * e2[0] - e1[0] * e2[2];
    normal[2] = e1[0] * e2[1] - e1[1] * e2[0];
}

const double WORLD_XY[9] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0};

void warp(const double* src, int n, const double* tgt, int num_target, const double* pts, int num_points,
          int dim, const double* plane, double* out) {
    if (dim != 2 && dim != 3)
        fail(WP_ERR_DIM);
    if (!all_finite(src, 3 * n))
        fail(WP_ERR_SOURCE_NOT_FINITE);
    if (!all_finite(tgt, 3 * num_target))
        fail(WP_ERR_TARGET_NOT_FINITE);
    if (!all_finite(pts, 3 * num_points))
        fail(WP_ERR_POINTS_NOT_FINITE);
    double origin[3], e1[3], e2[3], normal[3];
    if (dim == 2)
        frame_of_plane(plane ? plane : WORLD_XY, origin, e1, e2, normal);
    if (num_target != n)
        fail(WP_ERR_MISMATCHED);
    if (n < dim + 1)
        fail(WP_ERR_TOO_FEW);

    // local: every point as the coordinates the warp is fitted over, and in
    // 2D its height above the plane besides.
    auto local = [&](const double* flat, int i, double& height) {
        const double* p = flat + 3 * i;
        if (dim == 3) {
            height = 0.0;
            return Vec{p[0], p[1], p[2]};
        }
        double d[3] = {p[0] - origin[0], p[1] - origin[1], p[2] - origin[2]};
        height = dot(d, normal);
        return Vec{dot(d, e1), dot(d, e2)};
    };

    std::vector<Vec> src_at, tgt_at;
    Vec src_h, tgt_h;
    for (int i = 0; i < n; ++i) {
        double h;
        src_at.push_back(local(src, i, h));
        src_h.push_back(h);
        tgt_at.push_back(local(tgt, i, h));
        tgt_h.push_back(h);
    }
    Vec centre;
    double scale;
    frame(src_at, dim, centre, scale);
    if (scale == 0.0)
        fail(WP_ERR_COINCIDE, 0.0, 1.0);

    auto scaled = [&](const Vec& p) {
        Vec out(dim);
        for (int k = 0; k < dim; ++k)
            out[k] = (p[k] - centre[k]) / scale;
        return out;
    };

    std::vector<Vec> s, t;
    for (int i = 0; i < n; ++i) {
        s.push_back(scaled(src_at[i]));
        Vec q = scaled(tgt_at[i]);
        if (dim == 2)
            q.push_back((tgt_h[i] - src_h[i]) / scale);
        t.push_back(q);
    }
    check_distinct(s, dim);
    check_not_flat(s, dim);

    Fit fit(s, t, dim);
    int cols = (int)t[0].size();
    const Vec zero(cols, 0.0);
    double reach = 1.0;
    for (const Vec& q : t) {
        double r = std::sqrt(dist2(q, zero, cols));
        if (reach < r)  // max(reach, r), as Python's keeps the first of equals
            reach = r;
    }
    for (int i = 0; i < n; ++i) {
        double miss = std::sqrt(dist2(fit(s[i]), t[i], cols));
        if (!(miss <= FIT_TOL * reach))
            fail(WP_ERR_MISSED, (double)i, miss);
    }

    std::vector<double> result;
    result.reserve(3 * (size_t)num_points);
    for (int i = 0; i < num_points; ++i) {
        double height;
        Vec p = local(pts, i, height);
        Vec moved = fit(scaled(p));
        Vec placed(dim);
        for (int k = 0; k < dim; ++k)
            placed[k] = moved[k] * scale + centre[k];
        if (dim == 3) {
            result.insert(result.end(), placed.begin(), placed.end());
        } else {
            double up = height + moved[2] * scale;
            for (int k = 0; k < 3; ++k)
                result.push_back(origin[k] + placed[0] * e1[k] + placed[1] * e2[k] + up * normal[k]);
        }
    }
    if (!all_finite(result.data(), (int)result.size()))
        fail(WP_ERR_NOT_FINITE_RESULT);
    for (size_t k = 0; k < result.size(); ++k)
        out[k] = result[k];
}

}  // namespace

extern "C" {

// Moves points by the thin-plate spline through paired control points.
//
// Inputs (read-only):
//   source, num_source   control points where they are, x y z each
//   target, num_target   where each goes; the counts must agree
//   points, num_points   the points to warp, x y z each; 0 or more
//   dim                  3: all of space; 2: over the plane
//   plane                for dim 2: 9 doubles, origin, x axis, y axis.
//                        Null is World XY; dim 3 does not read it.
//
// Outputs (caller-allocated):
//   out_points  3 * num_points doubles: the warped points, in order
//   out_detail  3 doubles, nullable: for WP_ERR_COINCIDE the two source
//               points' indices; for WP_ERR_MISSED the control point's index
//               and how far it landed from its target, after scaling
//
// Returns WP_OK or a negative WP_ERR_* code, when out_points is untouched.
DLL_EXPORT int warp_points(const double* source, int num_source, const double* target, int num_target,
                           const double* points, int num_points, int dim, const double* plane,
                           double* out_points, double* out_detail) {
    if (num_source < 0 || num_target < 0 || num_points < 0 ||
        (num_source > 0 && source == nullptr) || (num_target > 0 && target == nullptr) ||
        (num_points > 0 && (points == nullptr || out_points == nullptr)))
        return WP_ERR_BAD_ARGUMENT;
    try {
        warp(source, num_source, target, num_target, points, num_points, dim, plane, out_points);
        return WP_OK;
    } catch (const Failure& f) {
        if (out_detail)
            for (int k = 0; k < 3; ++k)
                out_detail[k] = f.detail[k];
        return f.status;
    } catch (...) {
        return WP_ERR_INTERNAL;
    }
}

}  // extern "C"
