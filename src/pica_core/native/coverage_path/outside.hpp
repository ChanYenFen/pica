// coverage_path/outside.hpp
// Part of coverage_path.cpp, which includes the parts in order and is
// the only file that does: hence the anonymous namespace.
// Travel outside the region: coverage_path.plan_outside, its router
// (_OutsideRouter), the splitting of cells and the seed.

#pragma once

#include <queue>

#include "order.hpp"

namespace {

// --- travel outside the region -----------------------------------------------

const int CP_ERR_CLEARANCE = -11;      // "clearance must be greater than 0"
const int CP_ERR_EXTEND_ANGLE = -12;   // "extend_angle must lie strictly between -pi/2 and pi/2"
const int CP_ERR_START = -13;          // "start must lie outside the region, not in a hole, ..."
const int CP_ERR_OUTSIDE = -14;        // _blocked_message: a travel no order avoided
const int CP_ERR_UNREACHABLE = -15;    // _unreachable_message: a cell no way into keeps the clearance

// Thrown for those two, with what their messages need: the two ends of the
// travel or a point in the cell, then a clearance that plans (0 if none).
struct Stuck {
    int code;
    std::vector<double> at;
};

// math.pi, and ARC_STEP and LEAD_STEP as the Python divides it.
const double PI = 3.141592653589793;
const double ARC_STEP = PI / 8;
const double LEAD_STEP = PI / 36;

double point_segment_distance(const Pt& p, const Pt& a, const Pt& b) {
    double dx = b.x - a.x, dy = b.y - a.y;
    double L2 = dx * dx + dy * dy;
    if (L2 == 0.0)
        return dist(p, a);
    double t = std::min(std::max(((p.x - a.x) * dx + (p.y - a.y) * dy) / L2, 0.0), 1.0);
    return dist(p, {a.x + t * dx, a.y + t * dy});
}

// _segments_apart: whether ab and cd are at least r apart.
bool segments_apart(const Pt& a, const Pt& b, const Pt& c, const Pt& d, double r) {
    double o1 = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
    double o2 = (b.x - a.x) * (d.y - a.y) - (b.y - a.y) * (d.x - a.x);
    double o3 = (d.x - c.x) * (a.y - c.y) - (d.y - c.y) * (a.x - c.x);
    double o4 = (d.x - c.x) * (b.y - c.y) - (d.y - c.y) * (b.x - c.x);
    if (((o1 > 0.0 && o2 < 0.0) || (o1 < 0.0 && o2 > 0.0)) &&
        ((o3 > 0.0 && o4 < 0.0) || (o3 < 0.0 && o4 > 0.0)))
        return false;
    return point_segment_distance(a, c, d) >= r && point_segment_distance(b, c, d) >= r &&
           point_segment_distance(c, a, b) >= r && point_segment_distance(d, a, b) >= r;
}

// _capsule_span: the t where p + t w is nearer than r to ab, as [lo, hi];
// false for none. Python's min and max keep the first of equals, as
// std::min and std::max do with the arguments in the same order.
bool capsule_span(const Pt& p, const Pt& w, const Pt& a, const Pt& b, double r, double& lo_out,
                  double& hi_out) {
    bool any = false;
    double lo_all = 0.0, hi_all = 0.0;
    auto add = [&](double t0, double t1) {
        if (!any) {
            lo_all = t0;
            hi_all = t1;
            any = true;
        } else {
            lo_all = std::min(lo_all, t0);
            hi_all = std::max(hi_all, t1);
        }
    };
    const Pt* ends[2] = {&a, &b};
    for (const Pt* c : ends) {
        double fx = p.x - c->x, fy = p.y - c->y;
        double B = fx * w.x + fy * w.y;
        double disc = B * B - (fx * fx + fy * fy - r * r);
        if (disc > 0.0) {
            double s = std::sqrt(disc);
            add(-B - s, -B + s);
        }
    }
    double ex = b.x - a.x, ey = b.y - a.y;
    double L = norm(ex, ey);
    if (L > 0.0) {
        const double inf = std::numeric_limits<double>::infinity();
        double ux = ex / L, uy = ey / L;
        double fx = p.x - a.x, fy = p.y - a.y;
        double lo = -inf, hi = inf;
        const double v0[2] = {fx * ux + fy * uy, fy * ux - fx * uy};
        const double dv[2] = {w.x * ux + w.y * uy, w.y * ux - w.x * uy};
        const double vmin[2] = {0.0, -r}, vmax[2] = {L, r};
        for (int k = 0; k < 2; ++k) {
            if (dv[k] == 0.0) {
                if (!(vmin[k] < v0[k] && v0[k] < vmax[k])) {
                    lo = 1.0;
                    hi = 0.0;
                    break;
                }
            } else {
                double t0 = (vmin[k] - v0[k]) / dv[k], t1 = (vmax[k] - v0[k]) / dv[k];
                lo = std::max(lo, std::min(t0, t1));
                hi = std::min(hi, std::max(t0, t1));
            }
        }
        if (lo < hi)
            add(lo, hi);
    }
    if (!any)
        return false;
    lo_out = lo_all;
    hi_out = hi_all;
    return true;
}

Fill make_fill(int cell, const std::vector<Pt>& forward, const std::vector<Pt>& mirrored,
               const std::vector<std::vector<Pt>>& lines) {
    Fill f;
    f.cell = cell;
    f.walks[0] = forward;
    f.walks[1].assign(forward.rbegin(), forward.rend());
    f.walks[2] = mirrored;
    f.walks[3].assign(mirrored.rbegin(), mirrored.rend());
    f.lines = lines;
    return f;
}

// _end_normal: the sweep at a walk's end where the decomposition has none
// (along.hpp): the unit normal on the left of the first or last line, which
// ends there, in the line's own direction; the left of u if none does.
Pt end_normal(const Fill& fill, const Pt& end, const Pt& u) {
    const std::vector<Pt>* two[2] = {&fill.lines.front(), &fill.lines.back()};
    for (const std::vector<Pt>* line : two) {
        Pt a, b;
        if (end == line->back()) {
            a = (*line)[line->size() - 2];
            b = line->back();
        } else if (end == line->front()) {
            a = (*line)[0];
            b = (*line)[1];
        } else {
            continue;
        }
        double L = dist(a, b);
        if (L > 0.0)
            return {-(b.y - a.y) / L, (b.x - a.x) / L};
    }
    return {-u.y, u.x};
}

// _OutsideRouter. Unreachable is an infinite distance where the Python has
// None; a shut end is node -1.
struct OutsideRouter {
    double tol;
    std::vector<Fill>& fills;
    size_t ncells;  // len(fills), parts included: what Planner's sets of cells span
    double clear, clearance, blocked;
    std::vector<std::vector<Pt>> rings;
    std::vector<std::pair<Pt, Pt>> edges;
    double gx0 = 0.0, gy0 = 0.0, gh = 1.0;
    long long gnx = 0, gny = 0;
    std::vector<std::vector<int>> grid;  // _cells, row-major (i * gny + j)
    std::vector<int> seen;               // _segment_free's set, by stamp
    int stamp = 0;
    std::vector<Pt> nodes;
    std::vector<double> lead_length;
    std::vector<std::vector<std::pair<int, double>>> adj;
    std::map<Pt, int, PtLess> node;
    int shut = 0;
    Pt nrm{0.0, 0.0}, turn;
    bool has_nrm = true;
    std::vector<Pt> turns;  // (cos, sin) of k * LEAD_STEP
    std::vector<int> comp;
    std::vector<double> hole;
    struct Tree {
        std::vector<double> dist;
        std::vector<int> prev;
    };
    std::vector<Tree> trees;
    std::vector<char> have_tree;
    std::vector<std::array<double, 16>> gaps;  // as Router's, for Planner
    std::vector<char> have_gaps;

    OutsideRouter(const Decomposition& dec, std::vector<Fill>& f, const std::vector<int>& todo,
                  double clearance_, double extend_angle, const Pt& start, double t)
        : tol(t), fills(f), ncells(f.size()), clear(clearance_ - t), clearance(clearance_),
          blocked((double)(f.size() + 1)), rings(dec.rings) {
        for (const auto& r : rings)
            for (size_t i = 0; i < r.size(); ++i)
                edges.push_back({r[i], r[(i + 1) % r.size()]});
        seen.assign(edges.size(), 0);
        grid_edges();
        // No sweep direction (along.hpp): each lead finds its own.
        has_nrm = dec.has_angle;
        if (has_nrm)
            nrm = {-sin_alone(dec.angle), cos_alone(dec.angle)};
        turn = {cos_alone(extend_angle), sin_alone(extend_angle)};
        int m = (int)std::ceil(PI / LEAD_STEP - 1e-9);
        for (int k = 1; k < m; ++k)
            turns.push_back({cos_alone(k * LEAD_STEP), sin_alone(k * LEAD_STEP)});
        for (int c : todo)
            leads(fills[c]);
        bool in_ring = false;
        for (const auto& r : rings)
            in_ring = in_ring || point_in_ring(start, r);
        if (!free_at(start) || in_ring)
            throw Error{CP_ERR_START};
        node[start] = add(start, 0.0);
        for (const Pt& p : arc_nodes())
            if (free_at(p))
                add(p, 0.0);
        link(0);
    }

    // Leads for the ends of further fills (the parts of a split cell).
    void add_fills(size_t from) {
        size_t first = nodes.size();
        for (size_t i = from; i < fills.size(); ++i)
            leads(fills[i]);
        link(first);
    }

    void leads(const Fill& fill) {
        for (int d = 0; d < 4; ++d) {
            const std::vector<Pt>& w = fill.walks[d];
            const Pt* ends[2][2] = {{&w[0], &w[1]}, {&w[w.size() - 1], &w[w.size() - 2]}};
            for (const auto& e : ends) {
                if (node.count(*e[0]))
                    continue;
                int i = lead(*e[0], *e[1], fill);
                node[*e[0]] = i;
                shut += i < 0;
            }
        }
    }

    int add(const Pt& p, double length) {
        nodes.push_back(p);
        lead_length.push_back(length);
        adj.emplace_back();
        return (int)nodes.size() - 1;
    }

    void link(size_t first) {
        for (size_t j = first; j < nodes.size(); ++j)
            for (size_t i = 0; i < j; ++i)
                if (segment_free(nodes[i], nodes[j])) {
                    double w = dist(nodes[i], nodes[j]);
                    adj[i].push_back({(int)j, w});
                    adj[j].push_back({(int)i, w});
                }
        size_t n = nodes.size();
        std::vector<int> root(n);
        for (size_t i = 0; i < n; ++i)
            root[i] = (int)i;
        auto find = [&](int i) {
            while (root[i] != i) {
                root[i] = root[root[i]];
                i = root[i];
            }
            return i;
        };
        for (size_t i = 0; i < n; ++i)
            for (const auto& e : adj[i]) {
                int b = find(e.first);
                root[find((int)i)] = b;
            }
        comp.assign(n, 0);
        hole.assign(n, 0.0);
        for (size_t i = 0; i < n; ++i) {
            comp[i] = find((int)i);
            for (const auto& r : rings)
                if (point_in_ring(nodes[i], r)) {
                    hole[i] = 1.0;
                    break;
                }
        }
        trees.assign(n, Tree());
        have_tree.assign(n, 0);
        gaps.clear();
        have_gaps.clear();
    }

    // _lead: the node a lead from end reaches, or -1 where none can leave.
    int lead(const Pt& end, const Pt& inner, const Fill& fill) {
        double ux = end.x - inner.x, uy = end.y - inner.y;
        double L = norm(ux, uy);
        ux = ux / L;
        uy = uy / L;
        double s = 1.0;
        Pt nrm = this->nrm;
        if (!has_nrm) {
            nrm = end_normal(fill, end, {ux, uy});
            if (fill.lines.size() > 1 && (end == fill.lines.front().front() || end == fill.lines.front().back()))
                s = -1.0;
        } else if (fill.lines.size() > 1) {
            double y = end.x * nrm.x + end.y * nrm.y;
            double y0 = fill.lines.front().front().x * nrm.x + fill.lines.front().front().y * nrm.y;
            double y1 = fill.lines.back().front().x * nrm.x + fill.lines.back().front().y * nrm.y;
            s = std::fabs(y - y0) <= std::fabs(y - y1) ? -1.0 : 1.0;
        }
        double ax = s * nrm.x, ay = s * nrm.y;
        std::vector<Pt> ways;
        if (turn.y != 0.0 && fill.lines.size() > 1)
            ways.push_back({turn.x * ux + turn.y * ax, turn.x * uy + turn.y * ay});
        ways.push_back({ux, uy});
        for (const Pt& w : ways) {
            double t = clear_along(end, w, clearance);
            Pt q{end.x + t * w.x, end.y + t * w.y};
            if (!enters(end, q))
                return add(q, t);
        }
        bool have = false;
        double best_t = 0.0;
        Pt best_q{0.0, 0.0};
        for (const Pt& cs : turns) {
            double c = cs.x, sn = cs.y;
            const Pt two[2] = {{c * ux + sn * ax, c * uy + sn * ay}, {c * ux - sn * ax, c * uy - sn * ay}};
            for (const Pt& w : two) {
                double t = clear_along(end, w, clearance);
                if (have && t >= best_t)
                    continue;
                Pt q{end.x + t * w.x, end.y + t * w.y};
                if (!enters(end, q)) {
                    have = true;
                    best_t = t;
                    best_q = q;
                }
            }
        }
        return have ? add(best_q, best_t) : -1;
    }

    double clear_along(const Pt& p, const Pt& w, double r) const {
        std::vector<std::pair<double, double>> spans;
        for (const auto& e : edges) {
            double t0, t1;
            if (capsule_span(p, w, e.first, e.second, r, t0, t1) && t1 > 0.0)
                spans.push_back({t0, t1});
        }
        std::sort(spans.begin(), spans.end());
        double t = 0.0;
        for (const auto& sp : spans) {
            if (sp.first > t)
                break;
            if (sp.second > t)
                t = sp.second;
        }
        return t;
    }

    bool enters(const Pt& p, const Pt& q) const {
        double dx = q.x - p.x, dy = q.y - p.y;
        double L = norm(dx, dy);
        if (L <= tol)
            return false;
        std::vector<double> ts = cut_params(p, q, edges, tol);
        for (size_t k = 0; k + 1 < ts.size(); ++k) {
            double t0 = ts[k], t1 = ts[k + 1];
            if ((t1 - t0) * L <= tol)
                continue;
            double tm = 0.5 * (t0 + t1);
            if (inside({p.x + tm * dx, p.y + tm * dy}))
                return true;
        }
        return false;
    }

    int parity(const Pt& p) const {
        int n = 0;
        for (const auto& r : rings)
            n += point_in_ring(p, r);
        return n % 2;
    }

    bool inside(const Pt& p) const {
        for (const auto& e : edges)
            if (on_segment(p, e.first, e.second, tol))
                return false;
        return parity(p) == 1;
    }

    // _free
    bool free_at(const Pt& p) const {
        for (const auto& e : edges)
            if (point_segment_distance(p, e.first, e.second) < clear)
                return false;
        return parity(p) == 0;
    }

    void cell_of(double x, double y, long long& i, long long& j) const {
        i = (long long)std::floor((x - gx0) / gh);
        j = (long long)std::floor((y - gy0) / gh);
    }

    void grid_edges() {
        double x1 = rings[0][0].x, y1 = rings[0][0].y;
        gx0 = x1;
        gy0 = y1;
        for (const auto& r : rings)
            for (const Pt& p : r) {
                gx0 = std::min(gx0, p.x);
                gy0 = std::min(gy0, p.y);
                x1 = std::max(x1, p.x);
                y1 = std::max(y1, p.y);
            }
        gh = std::max(2.0 * clearance, std::max(x1 - gx0, y1 - gy0) / 256.0);
        long long i1, j1;
        cell_of(x1, y1, i1, j1);
        gnx = i1 + 1;
        gny = j1 + 1;
        grid.assign((size_t)(gnx * gny), {});
        for (size_t k = 0; k < edges.size(); ++k) {
            const Pt& c = edges[k].first;
            const Pt& d = edges[k].second;
            long long a0, b0, a1, b1;
            cell_of(std::min(c.x, d.x), std::min(c.y, d.y), a0, b0);
            cell_of(std::max(c.x, d.x), std::max(c.y, d.y), a1, b1);
            for (long long i = a0; i <= a1; ++i)
                for (long long j = b0; j <= b1; ++j)
                    grid[(size_t)(i * gny + j)].push_back((int)k);
        }
    }

    // _segment_free. Its answer does not depend on the order the edges
    // are met in, only on which are met: the same as the Python's.
    bool segment_free(const Pt& a, const Pt& b) {
        double r = clear;
        int n = (int)(dist(a, b) / (0.5 * gh)) + 1;
        if (++stamp == 0) {
            std::fill(seen.begin(), seen.end(), 0);
            stamp = 1;
        }
        for (int k = 0; k <= n; ++k) {
            double t = (double)k / n;
            long long ci, cj;
            cell_of(a.x + t * (b.x - a.x), a.y + t * (b.y - a.y), ci, cj);
            for (long long i = ci - 1; i <= ci + 1; ++i) {
                if (i < 0 || i >= gnx)
                    continue;
                for (long long j = cj - 1; j <= cj + 1; ++j) {
                    if (j < 0 || j >= gny)
                        continue;
                    for (int e : grid[(size_t)(i * gny + j)]) {
                        if (seen[e] == stamp)
                            continue;
                        seen[e] = stamp;
                        if (!segments_apart(a, b, edges[e].first, edges[e].second, r))
                            return false;
                    }
                }
            }
        }
        return true;
    }

    std::vector<Pt> arc_nodes() const {
        std::vector<Pt> out;
        for (size_t k = 0; k < rings.size(); ++k) {
            const std::vector<Pt>& ring = rings[k];
            int depth = 0;
            for (size_t j = 0; j < rings.size(); ++j)
                if (j != k && point_in_ring(ring[0], rings[j]))
                    ++depth;
            bool left = (polygon_area(ring) > 0.0) == (depth % 2 == 0);
            size_t n = ring.size();
            for (size_t i = 0; i < n; ++i) {
                const Pt& p = ring[(i + n - 1) % n];
                const Pt& v = ring[i];
                const Pt& q = ring[(i + 1) % n];
                double e1x = v.x - p.x, e1y = v.y - p.y;
                double e2x = q.x - v.x, e2y = q.y - v.y;
                double cross = e1x * e2y - e1y * e2x;
                if (cross == 0.0 || (cross > 0.0) != left)
                    continue;
                double L1 = norm(e1x, e1y), L2 = norm(e2x, e2y);
                Pt n1, n2;
                if (left) {
                    n1 = {e1y / L1, -e1x / L1};
                    n2 = {e2y / L2, -e2x / L2};
                } else {
                    n1 = {-e1y / L1, e1x / L1};
                    n2 = {-e2y / L2, e2x / L2};
                }
                double dot = n1.x * n2.x + n1.y * n2.y;
                double tau = std::atan2(std::fabs(cross) / (L1 * L2), dot);
                int m = std::max(1, (int)std::ceil(tau / ARC_STEP - 1e-9));
                if (m == 1) {
                    double k1 = clearance / (1.0 + dot);
                    out.push_back({v.x + k1 * (n1.x + n2.x), v.y + k1 * (n1.y + n2.y)});
                    continue;
                }
                double delta = tau / m;
                double r = clearance / cos_alone(0.5 * delta);
                double sense = cross > 0.0 ? 1.0 : -1.0;
                for (int j = 0; j < m; ++j) {
                    double phi = sense * (j + 0.5) * delta;
                    double c = cos_alone(phi), s = sin_alone(phi);
                    out.push_back({v.x + r * (c * n1.x - s * n1.y), v.y + r * (s * n1.x + c * n1.y)});
                }
            }
        }
        return out;
    }

    // _tree: Dijkstra from node i, heap entries compared as the Python's
    // (dist, node) tuples.
    const Tree& tree(int i) {
        if (have_tree[i])
            return trees[i];
        size_t n = nodes.size();
        Tree t;
        t.dist.assign(n, std::numeric_limits<double>::infinity());
        t.prev.assign(n, -1);
        t.dist[i] = 0.0;
        typedef std::pair<double, int> Entry;
        std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> heap;
        heap.push({0.0, i});
        while (!heap.empty()) {
            Entry top = heap.top();
            heap.pop();
            double d = top.first;
            int u = top.second;
            if (d > t.dist[u])
                continue;
            for (const auto& e : adj[u]) {
                double nd = d + e.second;
                if (nd < t.dist[e.first]) {
                    t.dist[e.first] = nd;
                    t.prev[e.first] = u;
                    heap.push({nd, e.first});
                }
            }
        }
        trees[i] = std::move(t);
        have_tree[i] = 1;
        return trees[i];
    }

    int node_of(const Pt& p) const {
        auto it = node.find(p);
        return it == node.end() ? -1 : it->second;
    }

    // component: the piece of the outside the end p opens onto, -1 if shut.
    int component(const Pt& p) const {
        int i = node_of(p);
        return i < 0 ? -1 : comp[i];
    }

    OptCost cost(const Pt& start, const Pt& goal) {
        OptCost out;
        out.ok = true;
        if (same(start, goal, tol))
            return out;
        int i = node_of(start), j = node_of(goal);
        double d = std::numeric_limits<double>::infinity();
        if (i >= 0 && j >= 0)
            d = tree(i).dist[j];
        if (d == std::numeric_limits<double>::infinity())
            out.c = {blocked, dist(start, goal)};
        else
            out.c = {hole[i], lead_length[i] + d + lead_length[j]};
        return out;
    }

    // costs, for Planner: to the four walks of cell; hidden is not read.
    Row4 costs(const Pt& start, int cell, const Bits&) {
        Row4 out;
        for (int d = 0; d < 4; ++d)
            out[d] = cost(start, fills[cell].walks[d].front());
        return out;
    }

    // floors, for Planner: the shortest travel to each entry when every cell
    // is still to come; every travel runs on the same table, so its length
    // is at least that. Where the table does not join them, the straight
    // distance.
    std::array<double, 4> floors(const Pt& start, int cell, const Bits& everything) {
        Row4 cs = costs(start, cell, everything);
        std::array<double, 4> out;
        for (int e = 0; e < 4; ++e)
            out[e] = cs[e].ok ? cs[e].c.len : dist(start, fills[cell].walks[e].front());
        return out;
    }

    std::vector<Pt> path(const Pt& start, const Pt& goal) {
        int i = node_of(start), j = node_of(goal);
        if (same(start, goal, tol) || i < 0 || j < 0 ||
            tree(i).dist[j] == std::numeric_limits<double>::infinity())
            return {start, goal};
        const std::vector<int>& prev = tree(i).prev;
        std::vector<Pt> chain;
        for (; j != -1; j = prev[j])
            chain.push_back(nodes[j]);
        std::vector<Pt> out = {start};
        for (size_t k = chain.size(); k-- > 0;)
            if (!same(chain[k], out.back(), tol))
                out.push_back(chain[k]);
        if (!same(goal, out.back(), tol))
            out.push_back(goal);
        if (out.size() == 1)
            out.push_back(goal);
        return out;
    }
};

// _reach: the pieces of the outside reachable from piece here through
// walks of the cells in todo, as flags by piece.
std::vector<char> reach_from(const OutsideRouter& router, const std::vector<Fill>& fills,
                             const std::vector<int>& todo, int here) {
    std::vector<char> reach(router.nodes.size(), 0);
    if (here < 0)
        return reach;
    reach[here] = 1;
    bool grown = true;
    while (grown) {
        grown = false;
        for (int c : todo)
            for (const auto& walk : fills[c].walks) {
                int in = router.component(walk.front());
                if (in >= 0 && reach[in]) {
                    int out = router.component(walk.back());
                    if (out >= 0 && !reach[out]) {
                        reach[out] = 1;
                        grown = true;
                    }
                }
            }
    }
    return reach;
}

// Whether some walk of fill enters on a piece in reach.
bool enterable(const OutsideRouter& router, const Fill& fill, const std::vector<char>& reach) {
    for (const auto& walk : fill.walks) {
        int in = router.component(walk.front());
        if (in >= 0 && reach[in])
            return true;
    }
    return false;
}

// _split_fill: lines before k and from k on, cut from the forward and
// mirrored walks.
std::pair<Fill, Fill> split_fill(const Fill& fill, size_t k) {
    const Pt& left_prev = fill.lines[k - 1].front();
    const Pt& right_prev = fill.lines[k - 1].back();
    const Pt& left = fill.lines[k].front();
    const Pt& right = fill.lines[k].back();
    std::vector<Pt> heads[2], tails[2];
    const int dirs[2] = {0, 2};
    for (int h = 0; h < 2; ++h) {
        const std::vector<Pt>& walk = fill.walks[dirs[h]];
        auto index = [&](const Pt& p) { return (size_t)(std::find(walk.begin(), walk.end(), p) - walk.begin()); };
        size_t end = std::max(index(left_prev), index(right_prev));
        size_t begin = std::min(index(left), index(right));
        heads[h].assign(walk.begin(), walk.begin() + end + 1);
        tails[h].assign(walk.begin() + begin, walk.end());
    }
    if (tails[0].front() != left)
        std::swap(tails[0], tails[1]);
    std::vector<std::vector<Pt>> lo(fill.lines.begin(), fill.lines.begin() + k);
    std::vector<std::vector<Pt>> hi(fill.lines.begin() + k, fill.lines.end());
    return {make_fill(fill.cell, heads[0], heads[1], lo), make_fill(fill.cell, tails[0], tails[1], hi)};
}

// _open_up: split cells until every cell in todo can be reached from start.
// fills grows by the parts, todo names them in place of the cells split,
// and parts gets (index, cell, first line, count) for each, by index.
void open_up(OutsideRouter& router, std::vector<Fill>& fills, std::vector<int>& todo, const Pt& start,
             std::vector<std::array<int, 4>>& parts_out) {
    std::map<int, std::array<int, 3>> parts;
    std::map<int, std::pair<int, int>> origin;
    while (true) {
        std::vector<char> reach = reach_from(router, fills, todo, router.component(start));
        bool all = true;
        for (int c : todo)
            all = all && enterable(router, fills[c], reach);
        if (all)
            break;
        int found = -1;
        for (int c : todo) {
            if (fills[c].lines.size() < 2)
                continue;
            bool shut = false, in = false, out = false;
            for (const auto& walk : fills[c].walks) {
                int p = router.component(walk.front());
                if (p < 0)
                    shut = true;
                else if (reach[p])
                    in = true;
                else
                    out = true;
            }
            if (!shut && in && out) {
                found = c;
                break;
            }
        }
        if (found < 0)
            break;
        auto o = origin.find(found);
        int cell = o != origin.end() ? o->second.first : found;
        int first = o != origin.end() ? o->second.second : 0;
        std::pair<Fill, Fill> ab = split_fill(fills[found], 1);
        size_t from = fills.size();
        fills.push_back(ab.first);
        fills.push_back(ab.second);
        for (int h = 0; h < 2; ++h) {
            int idx = (int)from + h;
            parts[idx] = {cell, first + h, (int)fills[idx].lines.size()};
            origin[idx] = {cell, first + h};
        }
        parts.erase(found);
        std::vector<int> next;
        for (int c : todo)
            if (c != found)
                next.push_back(c);
        next.push_back((int)from);
        next.push_back((int)from + 1);
        todo = next;
        router.ncells = fills.size();
        router.add_fills(from);
        router.blocked = (double)(fills.size() + 1);
    }
    parts_out.clear();
    for (const auto& kv : parts)
        parts_out.push_back({kv.first, kv.second[0], kv.second[1], kv.second[2]});
}

// _unreachable: the first cell in todo no walk of which enters on a piece
// reachable from start, or -1.
int unreachable(const OutsideRouter& router, const std::vector<Fill>& fills, const std::vector<int>& todo,
                const Pt& start) {
    std::vector<char> reach = reach_from(router, fills, todo, router.component(start));
    for (int c : todo)
        if (!enterable(router, fills[c], reach))
            return c;
    return -1;
}

std::vector<int> seed_outside(OutsideRouter& router, const std::vector<Fill>& fills,
                              const std::vector<int>& todo, const Pt& start);

// _plans: whether plan_outside succeeds at this clearance, judged by its
// seed walked the best way.
bool plans(const Decomposition& dec, const std::vector<Fill>& hatch, const std::vector<int>& todo,
           double clearance, double extend_angle, const Pt& start, double tol) {
    std::vector<Fill> fills(hatch);
    std::vector<int> rest(todo);
    std::vector<std::array<int, 4>> parts;
    OutsideRouter router(dec, fills, rest, clearance, extend_angle, start, tol);
    open_up(router, fills, rest, start, parts);
    if (unreachable(router, fills, rest, start) >= 0)
        return false;
    std::vector<int> cells = seed_outside(router, fills, rest, start);
    Planner<OutsideRouter> pl{router, fills, &start, tol};
    Cost best{0.0, 0.0};
    std::vector<int> walks;
    if (!pl.best_walks(pl.forward(cells), best, walks))
        return false;
    return best.vis < router.blocked;
}

// _workable_clearance: halving between 0 and clearance, then the value shown,
// rounded down to three figures, tried and lowered a step at a time.
double workable_clearance(const Decomposition& dec, const std::vector<Fill>& hatch, const std::vector<int>& todo,
                          double clearance, double extend_angle, const Pt& start, double tol) {
    double lo = 0.0, hi = clearance;
    for (int round = 0; round < 10; ++round) {
        double mid = 0.5 * (lo + hi);
        if (plans(dec, hatch, todo, mid, extend_angle, start, tol))
            lo = mid;
        else
            hi = mid;
    }
    if (lo == 0.0)
        return 0.0;
    double q = std::pow(10.0, std::floor(std::log10(lo)) - 2);
    double x = std::floor(lo / q) * q;
    for (int t = 0; t < 10; ++t) {
        if (x <= 0.0)
            break;
        if (plans(dec, hatch, todo, x, extend_angle, start, tol))
            return x;
        x -= q;
    }
    return 0.0;
}

// _all_reachable: whether every cell in rest can be entered from the piece
// exit_ opens onto, through walks of cells in rest.
bool all_reachable(const OutsideRouter& router, const std::vector<Fill>& fills, const std::vector<int>& rest,
                   const Pt& exit_) {
    if (rest.empty())
        return true;
    int here = router.component(exit_);
    if (here < 0)
        return false;
    std::vector<char> reach = reach_from(router, fills, rest, here);
    for (int c : rest)
        if (!enterable(router, fills[c], reach))
            return false;
    return true;
}

// _seed_outside: greedy from start under Fleury's rule.
std::vector<int> seed_outside(OutsideRouter& router, const std::vector<Fill>& fills,
                              const std::vector<int>& todo, const Pt& start) {
    std::set<int> remaining(todo.begin(), todo.end());
    std::vector<int> cells;
    Pt pos = start;
    while (!remaining.empty()) {
        std::vector<std::pair<int, int>> cands;
        std::vector<Cost> steps;
        for (int c : remaining)
            for (int d = 0; d < 4; ++d) {
                cands.push_back({c, d});
                steps.push_back(router.cost(pos, fills[c].walks[d].front()).c);
            }
        std::vector<int> ranked(cands.size());
        for (size_t k = 0; k < ranked.size(); ++k)
            ranked[k] = (int)k;
        std::sort(ranked.begin(), ranked.end(), [&](int a, int b) {
            if (steps[a] < steps[b])
                return true;
            if (steps[b] < steps[a])
                return false;
            return a < b;
        });
        int pick = -1;
        for (int k : ranked) {
            if (steps[k].vis >= router.blocked)
                break;
            int c = cands[k].first, d = cands[k].second;
            std::vector<int> rest;
            for (int r : remaining)
                if (r != c)
                    rest.push_back(r);
            if (all_reachable(router, fills, rest, fills[c].walks[d].back())) {
                pick = k;
                break;
            }
        }
        if (pick < 0)
            pick = ranked[0];
        int c = cands[pick].first, d = cands[pick].second;
        cells.push_back(c);
        remaining.erase(c);
        pos = fills[c].walks[d].back();
    }
    return cells;
}

PlanOut plan_outside(const Decomposition& dec, const std::vector<Fill>& hatch, double clearance,
                     double extend_angle, const Pt& start, int kicks, double tol) {
    if (!(clearance > 0.0))
        throw Error{CP_ERR_CLEARANCE};
    if (!(std::fabs(extend_angle) < 0.5 * PI))
        throw Error{CP_ERR_EXTEND_ANGLE};
    if (kicks < 0)
        throw Error{CP_ERR_KICKS};
    if (tol < 0.0)
        throw Error{CP_ERR_NEGATIVE_TOL};
    std::vector<int> todo;
    for (size_t c = 0; c < dec.cells.size(); ++c)
        if (!hatch[c].lines.empty())
            todo.push_back((int)c);
    PlanOut out;
    if (todo.empty())
        return out;
    std::vector<Fill> fills(hatch);
    OutsideRouter router(dec, fills, todo, clearance, extend_angle, start, tol);
    std::vector<int> cells_todo(todo);
    open_up(router, fills, todo, start, out.parts);
    int stuck = unreachable(router, fills, todo, start);
    if (stuck >= 0) {
        double limit = workable_clearance(dec, hatch, cells_todo, clearance, extend_angle, start, tol);
        Pt m = line_mid(fills[stuck].lines[fills[stuck].lines.size() / 2]);  // _middle
        throw Stuck{CP_ERR_UNREACHABLE, {m.x, m.y, limit}};
    }
    std::vector<int> cells = seed_outside(router, fills, todo, start);
    Planner<OutsideRouter> pl{router, fills, &start, tol};
    std::vector<int> walks;
    pl.improve(cells, walks, kicks);

    // _first_blocked
    Pt pos = start;
    for (size_t i = 0; i < cells.size(); ++i) {
        const std::vector<Pt>& walk = fills[cells[i]].walks[walks[i]];
        if (router.cost(pos, walk.front()).c.vis >= router.blocked) {
            double limit = workable_clearance(dec, hatch, cells_todo, clearance, extend_angle, start, tol);
            throw Stuck{CP_ERR_OUTSIDE, {pos.x, pos.y, walk.front().x, walk.front().y, limit}};
        }
        pos = walk.back();
    }

    // _assemble_outside
    pos = start;
    for (size_t i = 0; i < cells.size(); ++i) {
        int c = cells[i], d = walks[i];
        const std::vector<Pt>& walk = fills[c].walks[d];
        std::vector<Pt> p = router.path(pos, walk.front());
        if (!same(p.front(), p.back(), router.tol))
            out.pieces.push_back({1, p, -1, -1, 0.0, {}});
        out.order.push_back({c, d});
        out.pieces.push_back({0, walk, c, d, 0.0, {}});
        pos = walk.back();
    }
    return out;
}

}  // namespace
