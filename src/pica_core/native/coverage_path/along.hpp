// coverage_path/along.hpp
// Part of coverage_path.cpp, which includes the parts in order and is
// the only file that does: hence the anonymous namespace.
// Coverage along given fill lines: coverage_along.decompose_along and
// fill_along. The Python module is the reference, function for function, in
// its order; read its docstrings for why. Every loop here runs in the order
// the Python's does, and every tie falls the way the Python's falls, so the
// cells, rows and walks are the same to the bit.

#pragma once

#include "outside.hpp"

namespace {

// Refusals that name where: the detail goes back in the result's F_DETAIL,
// and the Python bridge writes the message coverage_along raises.
const int CP_ERR_REACH = -20;          // "reach cannot be negative"
const int CP_ERR_CURVE_SHORT = -21;    // i: "curves[i] has fewer than 3 points"
const int CP_ERR_LINE_SHORT = -22;     // i: "fill_curves[i] has fewer than 2 points"
const int CP_ERR_LINE_CLOSED = -23;    // i: "fill_curves[i] is closed..."
const int CP_ERR_LINE_INSIDE = -24;    // i, at_end, x, y, t (NaN: never), reach
const int CP_ERR_LINES_CROSS = -25;    // i, j, x, y (i == j: crosses itself)
const int CP_ERR_NO_BOUNDARY = -26;    // x, y: "the fill lines about ... reach no boundary..."
const int CP_ERR_IN_HOLE = -27;        // x, y: "... lie inside a hole that no fill line reaches"
const int CP_ERR_ORDER_FACE = -28;     // i, j, x, y: "out of order: ... face each other..."
const int CP_ERR_ORDER_SIDES = -29;    // i, j: "out of order: fill_curves[i] lies on both sides of ..."
const int CP_ERR_ORDER_RING = -30;     // "out of order: their rows close in a ring"
const int CP_ERR_OUTLINE = -31;        // "internal: a cell's faces do not join into one outline"

struct AlongError {
    int code;
    std::vector<double> detail;
};

// AlongCell's extra: the rows as polylines, their lines, and the sides.
struct AlongCell {
    std::vector<std::vector<Pt>> rows;
    std::vector<int> row_ids;
    std::vector<std::pair<std::vector<Pt>, std::vector<Pt>>> sides;  // (left, right)
};

struct Along {
    Decomposition dec;            // cells' outlines, portals (with paths), rings; no angle
    std::vector<AlongCell> cells;
};

double point_segment(const Pt& p, const Pt& a, const Pt& b) {
    double dx = b.x - a.x, dy = b.y - a.y;
    double L2 = dx * dx + dy * dy;
    double t = L2 == 0.0 ? 0.0 : std::min(std::max(((p.x - a.x) * dx + (p.y - a.y) * dy) / L2, 0.0), 1.0);
    return dist(p, {a.x + t * dx, a.y + t * dy});
}

std::vector<Pt> dedupe(const std::vector<Pt>& pts, double tol) {
    std::vector<Pt> out;
    for (const Pt& p : pts)
        if (out.empty() || !same(out.back(), p, tol))
            out.push_back(p);
    return out;
}

// Python's float %, which takes the sign of the divisor.
double py_mod(double x, double m) {
    double r = std::fmod(x, m);
    if (r != 0.0) {
        if ((m < 0.0) != (r < 0.0))
            r += m;
    } else {
        r = std::copysign(0.0, m);
    }
    return r;
}

// --- the region --------------------------------------------------------------

struct REdge {
    Pt a, b;
    int ring, index;
};

struct Region {
    double tol;
    std::vector<REdge> edges;
    double x0, y0, h;
    int g;
    std::vector<std::vector<int>> grid;   // g * g cells
    std::vector<std::vector<int>> bands;  // g bands of y

    Region(const std::vector<std::vector<Pt>>& rings, double t) : tol(t) {
        for (size_t r = 0; r < rings.size(); ++r)
            for (size_t i = 0; i < rings[r].size(); ++i)
                edges.push_back({rings[r][i], rings[r][(i + 1) % rings[r].size()], (int)r, (int)i});
        double xmin = rings[0][0].x, xmax = xmin, ymin = rings[0][0].y, ymax = ymin;
        for (const auto& ring : rings)
            for (const Pt& p : ring) {
                xmin = std::min(xmin, p.x); xmax = std::max(xmax, p.x);
                ymin = std::min(ymin, p.y); ymax = std::max(ymax, p.y);
            }
        x0 = xmin;
        y0 = ymin;
        g = std::max(1, (int)std::sqrt((double)edges.size()));
        h = std::max(std::max(xmax - x0, ymax - y0), 1e-12) / g;
        grid.assign((size_t)g * g, {});
        bands.assign(g, {});
        for (size_t k = 0; k < edges.size(); ++k) {
            const Pt& p = edges[k].a;
            const Pt& q = edges[k].b;
            int i0 = ci(std::min(p.x, q.x) - tol), j0 = cj(std::min(p.y, q.y) - tol);
            int i1 = ci(std::max(p.x, q.x) + tol), j1 = cj(std::max(p.y, q.y) + tol);
            for (int i = i0; i <= i1; ++i)
                for (int j = j0; j <= j1; ++j)
                    grid[(size_t)i * g + j].push_back((int)k);
            for (int j = cj(std::min(p.y, q.y)); j <= cj(std::max(p.y, q.y)); ++j)
                bands[j].push_back((int)k);
        }
    }

    // min(max(int(v), 0), g - 1), int() truncating toward zero.
    int clamp_index(double v) const {
        if (!(v > 0.0))
            return 0;
        if (v >= (double)(g - 1))
            return g - 1;
        return (int)v;
    }
    int ci(double x) const { return clamp_index((x - x0) / h); }
    int cj(double y) const { return clamp_index((y - y0) / h); }

    std::vector<int> near(double ax, double ay, double bx, double by) const {
        int i0 = ci(ax), j0 = cj(ay), i1 = ci(bx), j1 = cj(by);
        std::vector<int> out;
        for (int i = i0; i <= i1; ++i)
            for (int j = j0; j <= j1; ++j) {
                const auto& cell = grid[(size_t)i * g + j];
                out.insert(out.end(), cell.begin(), cell.end());
            }
        std::sort(out.begin(), out.end());
        out.erase(std::unique(out.begin(), out.end()), out.end());
        return out;
    }

    std::vector<std::pair<Pt, Pt>> near_segment(const Pt& a, const Pt& b) const {
        std::vector<std::pair<Pt, Pt>> out;
        for (int k : near(std::min(a.x, b.x) - tol, std::min(a.y, b.y) - tol,
                          std::max(a.x, b.x) + tol, std::max(a.y, b.y) + tol))
            out.push_back({edges[k].a, edges[k].b});
        return out;
    }

    std::vector<std::pair<double, int>> edges_at(const Pt& p) const {
        std::vector<std::pair<double, int>> out;
        for (int k : near(p.x - tol, p.y - tol, p.x + tol, p.y + tol))
            if (on_segment(p, edges[k].a, edges[k].b, tol))
                out.push_back({point_segment(p, edges[k].a, edges[k].b), k});
        return out;
    }

    bool on_boundary(const Pt& p) const { return !edges_at(p).empty(); }

    bool inside(const Pt& p) const {
        bool in = false;
        for (int k : bands[cj(p.y)]) {
            const Pt& a = edges[k].a;
            const Pt& b = edges[k].b;
            if ((a.y > p.y) != (b.y > p.y))
                if (p.x < a.x + (p.y - a.y) * (b.x - a.x) / (b.y - a.y))
                    in = !in;
        }
        return in;
    }

    bool strictly_inside(const Pt& p) const { return inside(p) && !on_boundary(p); }

    // The least t > tol at which p + t d meets an edge; false if none.
    bool ray_hit(const Pt& p, const Pt& d, double& best) const {
        bool found = false;
        for (const REdge& e : edges) {
            double ex = e.b.x - e.a.x, ey = e.b.y - e.a.y;
            double denom = d.x * ey - d.y * ex;
            if (denom == 0.0)
                continue;
            double ax = e.a.x - p.x, ay = e.a.y - p.y;
            double t = (ax * ey - ay * ex) / denom;
            double u = (ax * d.y - ay * d.x) / denom;
            double slack = tol / std::max(norm(ex, ey), 1e-300);
            if (t > tol && -slack <= u && u <= 1.0 + slack && (!found || t < best)) {
                best = t;
                found = true;
            }
        }
        return found;
    }
};

// --- the lines ---------------------------------------------------------------

std::vector<Pt> extend_line(int i, const std::vector<Pt>& pts, const Region& region, double reach, double tol) {
    std::vector<Pt> out = pts;
    for (int at_end = 0; at_end < 2; ++at_end) {
        Pt end = at_end ? out[out.size() - 1] : out[0];
        Pt inner = at_end ? out[out.size() - 2] : out[1];
        if (!region.strictly_inside(end))
            continue;
        double L = dist(end, inner);
        Pt d{(end.x - inner.x) / L, (end.y - inner.y) / L};
        double t = 0.0;
        bool hit_any = region.ray_hit(end, d, t);
        if (!hit_any || t > reach + tol)
            throw AlongError{CP_ERR_LINE_INSIDE,
                             {(double)i, (double)at_end, end.x, end.y,
                              hit_any ? t : std::numeric_limits<double>::quiet_NaN(), reach}};
        Pt hit{end.x + t * d.x, end.y + t * d.y};
        if (at_end)
            out.push_back(hit);
        else
            out.insert(out.begin(), hit);
    }
    return out;
}

std::vector<std::vector<Pt>> clip_line(const std::vector<Pt>& pts, const Region& region, double tol) {
    std::vector<std::vector<Pt>> rows;
    std::vector<Pt> cur;
    bool open = false;
    for (size_t s = 0; s + 1 < pts.size(); ++s) {
        const Pt& a = pts[s];
        const Pt& b = pts[s + 1];
        std::vector<double> ts = cut_params(a, b, region.near_segment(a, b), tol);
        double L = dist(a, b);
        double dx = b.x - a.x, dy = b.y - a.y;
        auto at = [&](double t) -> Pt {
            if (t == 0.0)
                return a;
            if (t == 1.0)
                return b;
            return {a.x + t * dx, a.y + t * dy};
        };
        for (size_t k = 0; k + 1 < ts.size(); ++k) {
            double t0 = ts[k], t1 = ts[k + 1];
            if ((t1 - t0) * L <= tol)
                continue;
            double tm = 0.5 * (t0 + t1);
            Pt m{a.x + tm * dx, a.y + tm * dy};
            if (!region.on_boundary(m) && region.inside(m)) {
                if (!open) {
                    cur.assign(1, at(t0));
                    open = true;
                }
                cur.push_back(at(t1));
            } else if (open) {
                rows.push_back(cur);
                open = false;
            }
        }
    }
    if (open)
        rows.push_back(cur);
    std::vector<std::vector<Pt>> out;
    for (const auto& r : rows) {
        std::vector<Pt> d = dedupe(r, tol);
        if (d.size() > 1)
            out.push_back(d);
    }
    return out;
}

inline double cross3(const Pt& o, const Pt& a, const Pt& b) {
    return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
}

std::vector<Pt> contacts(const Pt& a, const Pt& b, const Pt& c, const Pt& d, double tol) {
    double d1 = cross3(a, b, c), d2 = cross3(a, b, d), d3 = cross3(c, d, a), d4 = cross3(c, d, b);
    if (d1 * d2 < 0.0 && d3 * d4 < 0.0) {
        double t = d3 / (d3 - d4);
        return {{a.x + t * (b.x - a.x), a.y + t * (b.y - a.y)}};
    }
    std::vector<Pt> pts;
    if (on_segment(a, c, d, tol)) pts.push_back(a);
    if (on_segment(b, c, d, tol)) pts.push_back(b);
    if (on_segment(c, a, b, tol)) pts.push_back(c);
    if (on_segment(d, a, b, tol)) pts.push_back(d);
    if (pts.size() > 1) {
        size_t bp = 0, bq = 0;
        double best = -1.0;
        for (size_t p = 0; p < pts.size(); ++p)
            for (size_t q = 0; q < pts.size(); ++q) {
                double dd = dist(pts[p], pts[q]);
                if (dd > best) {
                    best = dd;
                    bp = p;
                    bq = q;
                }
            }
        Pt m{0.5 * (pts[bp].x + pts[bq].x), 0.5 * (pts[bp].y + pts[bq].y)};
        pts.push_back(m);
    }
    return pts;
}

struct ARow {
    int line;
    std::vector<Pt> pts;
    std::vector<std::pair<int, int>> cuts;  // (index in pts, vertex)
    std::vector<int> subs;                  // forward half-edges; each one's twin is the next
};

void check_crossings(const std::vector<ARow>& rows, const Region& region, double tol) {
    struct Seg {
        double x0, x1, y0, y1;
        int r, k;
        Pt a, b;
    };
    std::vector<Seg> segs;
    for (size_t r = 0; r < rows.size(); ++r) {
        const auto& pts = rows[r].pts;
        for (size_t k = 0; k + 1 < pts.size(); ++k) {
            const Pt& a = pts[k];
            const Pt& b = pts[k + 1];
            segs.push_back({std::min(a.x, b.x) - tol, std::max(a.x, b.x) + tol,
                            std::min(a.y, b.y) - tol, std::max(a.y, b.y) + tol, (int)r, (int)k, a, b});
        }
    }
    std::stable_sort(segs.begin(), segs.end(), [](const Seg& u, const Seg& v) { return u.x0 < v.x0; });
    std::vector<Seg> active;
    for (const Seg& s : segs) {
        std::vector<Seg> kept;
        for (const Seg& o : active)
            if (o.x1 >= s.x0)
                kept.push_back(o);
        active.swap(kept);
        for (const Seg& o : active) {
            if (o.y0 > s.y1 || s.y0 > o.y1)
                continue;
            if (o.r == s.r && std::abs(o.k - s.k) <= 1)
                continue;
            for (const Pt& p : contacts(o.a, o.b, s.a, s.b, tol)) {
                if (region.on_boundary(p))
                    continue;
                int ia = rows[o.r].line, ib = rows[s.r].line;
                throw AlongError{CP_ERR_LINES_CROSS,
                                 {(double)std::min(ia, ib), (double)std::max(ia, ib), p.x, p.y}};
            }
        }
        active.push_back(s);
    }
}

// --- the planar graph --------------------------------------------------------

struct Points {
    double tol, h;
    std::vector<Pt> pts;
    std::map<std::pair<long long, long long>, std::vector<int>> grid;

    explicit Points(double t) : tol(t), h(std::max(t, 1e-12)) {}

    int add(const Pt& p) {
        long long i = (long long)std::floor(p.x / h), j = (long long)std::floor(p.y / h);
        for (long long di = -1; di <= 1; ++di)
            for (long long dj = -1; dj <= 1; ++dj) {
                auto f = grid.find({i + di, j + dj});
                if (f == grid.end())
                    continue;
                for (int v : f->second)
                    if (same(pts[v], p, tol))
                        return v;
            }
        pts.push_back(p);
        grid[{i, j}].push_back((int)pts.size() - 1);
        return (int)pts.size() - 1;
    }
};

struct HalfEdge {
    int u, v;
    std::vector<Pt> pts;
    int row;  // -1 on the boundary
    bool forward;
};

struct Graph {
    std::vector<HalfEdge> he;
    std::map<int, std::vector<int>> out;

    int add(int u, int v, const std::vector<Pt>& pts, int row = -1, bool forward = true) {
        he.push_back({u, v, pts, row, forward});
        out[u].push_back((int)he.size() - 1);
        return (int)he.size() - 1;
    }

    double angle_out(int h) const {
        const auto& p = he[h].pts;
        return std::atan2(p[1].y - p[0].y, p[1].x - p[0].x);
    }

    double angle_back(int h) const {
        const auto& p = he[h].pts;
        size_t n = p.size();
        return std::atan2(p[n - 2].y - p[n - 1].y, p[n - 2].x - p[n - 1].x);
    }

    // -1 for none. allowed: null for every half-edge.
    int next(int h, const std::vector<char>* allowed) const {
        const double two_pi = 2.0 * PI;
        double ref = angle_back(h);
        int best = -1;
        double best_cw = 0.0;
        auto f = out.find(he[h].v);
        if (f == out.end())
            return -1;
        for (int g : f->second) {
            if (allowed && !(*allowed)[g])
                continue;
            double cw = py_mod(ref - angle_out(g), two_pi);
            if (cw <= 1e-15)
                cw = two_pi;
            if (best < 0 || cw < best_cw) {
                best = g;
                best_cw = cw;
            }
        }
        return best;
    }

    // Every loop, from each half-edge of order not yet seen (all, by index,
    // when order is null), following only the half-edges in it.
    std::vector<std::vector<int>> loops(const std::vector<int>* order) const {
        std::vector<char> allowed_set;
        if (order) {
            allowed_set.assign(he.size(), 0);
            for (int h : *order)
                allowed_set[h] = 1;
        }
        std::vector<int> all;
        if (!order) {
            for (size_t h = 0; h < he.size(); ++h)
                all.push_back((int)h);
            order = &all;
        }
        std::vector<char> seen(he.size(), 0);
        std::vector<std::vector<int>> outl;
        for (int h0 : *order) {
            if (seen[h0])
                continue;
            std::vector<int> loop;
            int h = h0;
            while (h >= 0 && !seen[h]) {
                seen[h] = 1;
                loop.push_back(h);
                h = next(h, allowed_set.empty() ? nullptr : &allowed_set);
            }
            outl.push_back(loop);
        }
        return outl;
    }

    std::vector<Pt> polygon(const std::vector<int>& loop) const {
        std::vector<Pt> pts;
        for (int h : loop)
            pts.insert(pts.end(), he[h].pts.begin(), he[h].pts.end() - 1);
        return pts;
    }
};

Graph build_graph(const std::vector<std::vector<Pt>>& rings, std::vector<ARow>& rows, const Region& region,
                  double tol) {
    Points points(tol);
    std::vector<std::vector<int>> ring_ids;
    std::set<int> ring_vertex;
    for (const auto& ring : rings) {
        std::vector<int> ids;
        for (const Pt& p : ring)
            ids.push_back(points.add(p));
        ring_vertex.insert(ids.begin(), ids.end());
        ring_ids.push_back(ids);
    }
    std::map<int, std::vector<std::pair<double, int>>> splits;  // edge -> (param, vertex)
    for (ARow& row : rows) {
        std::vector<Pt>& pts = row.pts;
        std::vector<size_t> cuts{0};
        for (size_t k = 1; k + 1 < pts.size(); ++k)
            if (region.on_boundary(pts[k]))
                cuts.push_back(k);
        cuts.push_back(pts.size() - 1);
        row.cuts.clear();
        for (size_t k : cuts) {
            int v = points.add(pts[k]);
            pts[k] = points.pts[v];
            row.cuts.push_back({(int)k, v});
            if (ring_vertex.count(v))
                continue;
            std::vector<std::pair<double, int>> on = region.edges_at(pts[k]);
            if (on.empty()) {
                std::pair<double, int> best{point_segment(pts[k], region.edges[0].a, region.edges[0].b), 0};
                for (size_t i = 1; i < region.edges.size(); ++i) {
                    std::pair<double, int> c{point_segment(pts[k], region.edges[i].a, region.edges[i].b), (int)i};
                    if (c < best)
                        best = c;
                }
                on.push_back(best);
            }
            int e = std::min_element(on.begin(), on.end())->second;
            const Pt& a = region.edges[e].a;
            const Pt& b = region.edges[e].b;
            double dx = b.x - a.x, dy = b.y - a.y;
            double t = ((pts[k].x - a.x) * dx + (pts[k].y - a.y) * dy) / (dx * dx + dy * dy);
            auto& sp = splits[e];
            bool have = false;
            for (const auto& x : sp)
                have = have || x.second == v;
            if (!have)
                sp.push_back({t, v});
        }
    }

    Graph graph;
    std::vector<bool> left;
    for (size_t k = 0; k < rings.size(); ++k) {
        int depth = 0;
        for (size_t j = 0; j < rings.size(); ++j)
            if (j != k && point_in_ring(rings[k][0], rings[j]))
                ++depth;
        left.push_back((polygon_area(rings[k]) > 0.0) == (depth % 2 == 0));
    }
    for (size_t e = 0; e < region.edges.size(); ++e) {
        const REdge& ed = region.edges[e];
        std::vector<int> ids{ring_ids[ed.ring][ed.index]};
        auto sp = splits.find((int)e);
        if (sp != splits.end()) {
            std::vector<std::pair<double, int>> sorted_sp = sp->second;
            std::sort(sorted_sp.begin(), sorted_sp.end());
            for (const auto& x : sorted_sp)
                ids.push_back(x.second);
        }
        ids.push_back(ring_ids[ed.ring][(ed.index + 1) % rings[ed.ring].size()]);
        std::vector<int> clean;
        for (size_t k = 0; k < ids.size(); ++k)
            if (k == 0 || ids[k] != ids[k - 1])
                clean.push_back(ids[k]);
        for (size_t k = 0; k + 1 < clean.size(); ++k) {
            int u = clean[k], v = clean[k + 1];
            if (left[ed.ring])
                graph.add(u, v, {points.pts[u], points.pts[v]});
            else
                graph.add(v, u, {points.pts[v], points.pts[u]});
        }
    }
    for (size_t r = 0; r < rows.size(); ++r) {
        ARow& row = rows[r];
        row.subs.clear();
        for (size_t c = 0; c + 1 < row.cuts.size(); ++c) {
            int k0 = row.cuts[c].first, u = row.cuts[c].second;
            int k1 = row.cuts[c + 1].first, v = row.cuts[c + 1].second;
            std::vector<Pt> seg(row.pts.begin() + k0, row.pts.begin() + k1 + 1);
            int f = graph.add(u, v, seg, (int)r, true);
            std::vector<Pt> back(seg.rbegin(), seg.rend());
            graph.add(v, u, back, (int)r, false);
            row.subs.push_back(f);
        }
    }
    return graph;
}

// --- the cut -----------------------------------------------------------------

std::vector<Pt> along_outline(const Graph& graph, const std::vector<std::vector<int>>& outer,
                              const std::vector<int>& faces, const std::vector<std::vector<Pt>>& oriented,
                              double tol) {
    if (faces.empty()) {
        const std::vector<Pt>& row = oriented[0];
        std::vector<Pt> both(row);
        for (size_t k = row.size() - 1; k-- > 1;)
            both.push_back(row[k]);
        return dedupe(both, tol);
    }
    std::set<int> hes;
    for (int f : faces)
        hes.insert(outer[f].begin(), outer[f].end());
    std::vector<int> keep;
    for (int h : hes) {
        if (graph.he[h].row >= 0) {
            int twin = graph.he[h].forward ? h + 1 : h - 1;
            if (hes.count(twin))
                continue;
        }
        keep.push_back(h);
    }
    std::vector<std::vector<int>> loops = graph.loops(&keep);
    while (loops.size() > 1) {
        std::vector<int> a = loops.back();
        loops.pop_back();
        bool joined = false;
        for (size_t i = 0; i < loops.size() && !joined; ++i) {
            const std::vector<int>& b = loops[i];
            std::set<int> oa, ob;
            for (int h : a) oa.insert(graph.he[h].u);
            for (int h : b) ob.insert(graph.he[h].u);
            int v = -1;
            for (int x : oa)
                if (ob.count(x)) {
                    v = x;
                    break;
                }
            if (v < 0)
                continue;
            size_t ka = 0, kb = 0;
            while (graph.he[a[ka]].u != v) ++ka;
            while (graph.he[b[kb]].u != v) ++kb;
            std::vector<int> merged(b.begin() + kb, b.end());
            merged.insert(merged.end(), b.begin(), b.begin() + kb);
            merged.insert(merged.end(), a.begin() + ka, a.end());
            merged.insert(merged.end(), a.begin(), a.begin() + ka);
            loops[i] = merged;
            joined = true;
        }
        if (!joined)
            throw AlongError{CP_ERR_OUTLINE, {}};
    }
    std::vector<Pt> pts = dedupe(graph.polygon(loops[0]), tol);
    if (pts.size() > 1 && same(pts.front(), pts.back(), tol))
        pts.pop_back();
    return pts;
}

std::pair<std::vector<Pt>, std::vector<Pt>> band_sides(const Graph& graph, const std::vector<int>& loop,
                                                       int lower, int upper) {
    size_t n = loop.size();
    auto arc_after = [&](int row) {
        size_t i = 0;
        while (!(graph.he[loop[i]].row == row && graph.he[loop[(i + 1) % n]].row != row))
            ++i;
        std::vector<Pt> pts;
        size_t k = (i + 1) % n;
        while (graph.he[loop[k]].row < 0) {
            pts.push_back(graph.he[loop[k]].pts.back());
            k = (k + 1) % n;
        }
        if (!pts.empty())
            pts.pop_back();
        return pts;
    };
    std::vector<Pt> left = arc_after(upper);
    std::reverse(left.begin(), left.end());
    return {left, arc_after(lower)};
}

Along decompose_along(const std::vector<std::vector<Pt>>& curves, const std::vector<std::vector<Pt>>& fill_curves,
                      double reach, double tol) {
    if (!(reach >= 0.0))
        throw AlongError{CP_ERR_REACH, {}};
    if (tol < 0.0)
        throw Error{CP_ERR_NEGATIVE_TOL};
    std::vector<std::vector<Pt>> rings;
    for (size_t i = 0; i < curves.size(); ++i) {
        std::vector<Pt> r = strip_closing(curves[i]);
        if (r.size() < 3)
            throw AlongError{CP_ERR_CURVE_SHORT, {(double)i}};
        rings.push_back(r);
    }
    std::vector<std::vector<Pt>> lines;
    for (size_t i = 0; i < fill_curves.size(); ++i) {
        std::vector<Pt> pts = dedupe(fill_curves[i], tol);
        if (pts.size() < 2)
            throw AlongError{CP_ERR_LINE_SHORT, {(double)i}};
        if (pts.size() > 2 && same(pts.front(), pts.back(), tol))
            throw AlongError{CP_ERR_LINE_CLOSED, {(double)i}};
        lines.push_back(pts);
    }
    Region region(rings, tol);

    std::vector<ARow> rows;
    for (size_t i = 0; i < lines.size(); ++i)
        for (auto& r : clip_line(extend_line((int)i, lines[i], region, reach, tol), region, tol))
            rows.push_back({(int)i, r, {}, {}});
    check_crossings(rows, region, tol);
    Graph graph = build_graph(rings, rows, region, tol);
    const auto& he = graph.he;
    auto line = [&](int r) { return rows[r].line; };

    // Faces: each counter-clockwise loop, with the clockwise loops in it.
    std::vector<std::vector<int>> outer, inner;
    for (auto& loop : graph.loops(nullptr))
        (polygon_area(graph.polygon(loop)) > 0.0 ? outer : inner).push_back(loop);
    std::vector<std::vector<Pt>> polys;
    std::vector<double> areas;
    for (const auto& loop : outer) {
        polys.push_back(graph.polygon(loop));
        areas.push_back(polygon_area(polys.back()));
    }
    std::vector<int> face_of(he.size(), -1);
    for (size_t f = 0; f < outer.size(); ++f)
        for (int h : outer[f])
            face_of[h] = (int)f;
    std::vector<std::pair<int, std::vector<int>>> holes;  // face -> inner loops, in the Python's dict order
    for (size_t l = 0; l < inner.size(); ++l) {
        const Pt& probe = he[inner[l][0]].pts[0];
        int best = -1;
        for (size_t f = 0; f < outer.size(); ++f)
            if (point_in_ring(probe, polys[f]) && (best < 0 || areas[f] < areas[best]))
                best = (int)f;
        if (best < 0)
            continue;
        bool found = false;
        for (auto& hl : holes)
            if (hl.first == best) {
                hl.second.push_back((int)l);
                found = true;
            }
        if (!found)
            holes.push_back({best, {(int)l}});
    }

    std::vector<char> dropped(outer.size(), 0);
    for (const auto& hl : holes) {
        for (int l : hl.second) {
            const std::vector<int>& loop = inner[l];
            std::vector<Pt> hole = graph.polygon(loop);
            for (int h : loop)
                if (he[h].row >= 0)
                    throw AlongError{CP_ERR_NO_BOUNDARY, {hole[0].x, hole[0].y}};
            for (size_t g = 0; g < outer.size(); ++g) {
                if ((int)g == hl.first || !point_in_ring(polys[g][0], hole))
                    continue;
                for (int h : outer[g])
                    if (he[h].row >= 0)
                        throw AlongError{CP_ERR_IN_HOLE, {polys[g][0].x, polys[g][0].y}};
                dropped[g] = 1;
            }
        }
    }
    std::vector<int> faces;
    for (size_t f = 0; f < outer.size(); ++f)
        if (!dropped[f])
            faces.push_back((int)f);

    // Which faces lie on each side of each row: side 0 left of it as given, 1 right.
    typedef std::pair<int, int> RS;  // (row, side)
    std::map<RS, std::vector<int>> side_faces;
    std::map<int, std::vector<RS>> face_sides;
    for (int f : faces)
        face_sides[f];
    for (size_t r = 0; r < rows.size(); ++r)
        for (int s = 0; s < 2; ++s) {
            std::vector<int> fs;
            for (int h : rows[r].subs) {
                int f = face_of[s == 0 ? h : h + 1];
                if (std::find(fs.begin(), fs.end(), f) == fs.end())
                    fs.push_back(f);
                auto& sides = face_sides[f];
                if (std::find(sides.begin(), sides.end(), RS((int)r, s)) == sides.end())
                    sides.push_back({(int)r, s});
            }
            side_faces[{(int)r, s}] = fs;
        }

    // Bands, and the order they check.
    std::map<RS, int> link;
    std::map<std::pair<int, int>, int> band_of;
    std::set<int> bands;
    for (int f : faces) {
        const auto& sides = face_sides[f];
        if (sides.size() != 2 || sides[0].first == sides[1].first)
            continue;
        int r1 = sides[0].first, s1 = sides[0].second, r2 = sides[1].first, s2 = sides[1].second;
        if (std::abs(line(r1) - line(r2)) > 1)
            throw AlongError{CP_ERR_ORDER_FACE, {(double)std::min(line(r1), line(r2)),
                                                 (double)std::max(line(r1), line(r2)),
                                                 polys[f][0].x, polys[f][0].y}};
        if (line(r1) == line(r2))
            continue;
        if (side_faces[{r1, s1}] == std::vector<int>{f} && side_faces[{r2, s2}] == std::vector<int>{f}) {
            bands.insert(f);
            link[{r1, s1}] = r2;
            link[{r2, s2}] = r1;
            band_of[{r1, r2}] = f;
            band_of[{r2, r1}] = f;
        }
    }
    auto linked = [&](int r, int s) { return link.count({r, s}) > 0; };
    for (size_t r = 0; r < rows.size(); ++r)
        if (linked((int)r, 0) && linked((int)r, 1) && line(link[{(int)r, 0}]) == line(link[{(int)r, 1}]))
            throw AlongError{CP_ERR_ORDER_SIDES, {(double)line(link[{(int)r, 0}]), (double)line((int)r)}};

    // Chains of rows joined by bands: the cells with rows.
    std::vector<std::vector<int>> chains;
    std::vector<char> seen(rows.size(), 0);
    size_t seen_count = 0;
    for (size_t r = 0; r < rows.size(); ++r) {
        if (seen[r] || (linked((int)r, 0) && linked((int)r, 1)))
            continue;
        std::vector<int> chain;
        int prev = -1, cur = (int)r;
        while (cur >= 0 && !seen[cur]) {
            seen[cur] = 1;
            ++seen_count;
            chain.push_back(cur);
            int nxt = -1;
            for (int s = 0; s < 2 && nxt < 0; ++s)
                if (linked(cur, s) && link[{cur, s}] != prev)
                    nxt = link[{cur, s}];
            prev = cur;
            cur = nxt;
        }
        if (line(chain.back()) < line(chain.front()))
            std::reverse(chain.begin(), chain.end());
        chains.push_back(chain);
    }
    if (seen_count != rows.size())
        throw AlongError{CP_ERR_ORDER_RING, {}};

    std::stable_sort(chains.begin(), chains.end(), [&](const std::vector<int>& a, const std::vector<int>& b) {
        return std::make_pair(line(a[0]), a[0]) < std::make_pair(line(b[0]), b[0]);
    });
    // Each row pointed so that up (toward the next line) is on its left: up[r] 0 left, 1 right.
    std::vector<int> up(rows.size(), 0), cell_of_row(rows.size(), -1);
    auto link_or = [&](int r, int s) { return linked(r, s) ? link[{r, s}] : -1; };
    for (size_t c = 0; c < chains.size(); ++c) {
        const auto& chain = chains[c];
        for (size_t k = 0; k < chain.size(); ++k) {
            int r = chain[k];
            int u;
            if (chain.size() > 1) {
                if (k + 1 < chain.size())
                    u = link_or(r, 0) == chain[k + 1] ? 0 : 1;
                else
                    u = link_or(r, 0) == chain[k - 1] ? 1 : 0;
            } else {
                int score[2] = {0, 0};
                for (int s = 0; s < 2; ++s)
                    for (int f : side_faces[{r, s}])
                        for (const RS& o : face_sides[f])
                            if (o.first != r)
                                score[s] += (line(o.first) > line(r)) - (line(o.first) < line(r));
                u = score[1] > score[0] ? 1 : 0;
            }
            up[r] = u;
            cell_of_row[r] = (int)c;
        }
    }

    // Every other face goes to a cell with rows, or is a cell of its own.
    std::map<int, int> face_cell;
    for (int f : bands)
        face_cell[f] = cell_of_row[face_sides[f][0].first];
    std::vector<int> extra;
    for (int f : faces) {
        if (bands.count(f))
            continue;
        const auto& sides = face_sides[f];
        int target = -1;
        if (!sides.empty()) {
            int lo = line(sides[0].first), hi = lo;
            for (const RS& o : sides) {
                lo = std::min(lo, line(o.first));
                hi = std::max(hi, line(o.first));
            }
            std::vector<int> low, high;
            for (const RS& o : sides) {
                if (line(o.first) == lo && std::find(low.begin(), low.end(), o.first) == low.end())
                    low.push_back(o.first);
                if (line(o.first) == hi && std::find(high.begin(), high.end(), o.first) == high.end())
                    high.push_back(o.first);
            }
            int pick = low.size() == 1 ? low[0] : high.size() == 1 ? high[0] : -1;
            if (pick >= 0) {
                int c = cell_of_row[pick];
                int count = 0;
                for (const RS& o : sides)
                    count += cell_of_row[o.first] == c;
                if (count == 1)
                    target = c;
            }
        }
        if (target < 0) {
            face_cell[f] = (int)(chains.size() + extra.size());
            extra.push_back(f);
        } else {
            face_cell[f] = target;
        }
    }

    // Outlines, rows, sides.
    std::map<int, std::vector<int>> members;
    for (int f : faces)
        members[face_cell[f]].push_back(f);
    Along out;
    for (size_t c = 0; c < chains.size() + extra.size(); ++c) {
        std::vector<int> chain = c < chains.size() ? chains[c] : std::vector<int>();
        AlongCell ac;
        for (int r : chain) {
            std::vector<Pt> pts = rows[r].pts;
            if (up[r] == 1)
                std::reverse(pts.begin(), pts.end());
            ac.rows.push_back(pts);
            ac.row_ids.push_back(line(r));
        }
        auto m = members.find((int)c);
        Cell cell;
        cell.outline = along_outline(graph, outer, m == members.end() ? std::vector<int>() : m->second,
                                     ac.rows, tol);
        for (size_t k = 0; k + 1 < chain.size(); ++k)
            ac.sides.push_back(band_sides(graph, outer[band_of[{chain[k], chain[k + 1]}]], chain[k], chain[k + 1]));
        out.dec.cells.push_back(cell);
        out.cells.push_back(ac);
    }

    // Portals: every stretch of row with another cell across it.
    for (size_t r = 0; r < rows.size(); ++r) {
        int c = cell_of_row[r];
        for (int s = 0; s < 2; ++s) {
            std::vector<std::pair<int, std::vector<Pt>>> runs;
            for (int h : rows[r].subs) {
                int other = face_cell[face_of[s == 0 ? h : h + 1]];
                if (other == c)
                    continue;
                if (!runs.empty() && runs.back().first == other && runs.back().second.back() == he[h].pts[0])
                    runs.back().second.insert(runs.back().second.end(), he[h].pts.begin() + 1, he[h].pts.end());
                else
                    runs.push_back({other, he[h].pts});
            }
            for (auto& run : runs) {
                std::vector<Pt> path = run.second;
                if (up[r] == 1)
                    std::reverse(path.begin(), path.end());
                int a = s == up[r] ? c : run.first;
                int b = s == up[r] ? run.first : c;
                out.dec.portals.push_back({a, b, path.front(), path.back(), path});
            }
        }
    }
    out.dec.has_angle = false;
    out.dec.rings = rings;
    return out;
}

// --- the fill ----------------------------------------------------------------

std::vector<Pt> along_zigzag(const AlongCell& cell, bool from_left) {
    std::vector<Pt> pts;
    bool at_left = from_left;
    for (size_t k = 0; k < cell.rows.size(); ++k) {
        if (k > 0) {
            const auto& side = at_left ? cell.sides[k - 1].second : cell.sides[k - 1].first;
            pts.insert(pts.end(), side.begin(), side.end());
            at_left = !at_left;
        }
        const auto& row = cell.rows[k];
        size_t n = row.size();
        for (size_t i = 0; i < n; ++i) {
            const Pt& p = at_left ? row[i] : row[n - 1 - i];
            if (pts.empty() || pts.back() != p)
                pts.push_back(p);
        }
    }
    return pts;
}

std::vector<Fill> fill_along(const Along& along) {
    std::vector<Fill> fills;
    for (size_t i = 0; i < along.cells.size(); ++i) {
        const AlongCell& cell = along.cells[i];
        if (cell.rows.empty()) {
            fills.push_back(make_fill((int)i, {}, {}, {}));
            continue;
        }
        fills.push_back(make_fill((int)i, along_zigzag(cell, true), along_zigzag(cell, false), cell.rows));
    }
    return fills;
}

}  // namespace
