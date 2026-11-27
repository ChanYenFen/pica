// coverage_path/travel.hpp
// Part of coverage_path.cpp, which includes the parts in order and is
// the only file that does: hence the anonymous namespace.
// The travel's parts: segment tests, pieces and their visible length,
// costs, links and the search over them.

#pragma once

#include "fill.hpp"

namespace {

// --- the travel --------------------------------------------------------------

const int CP_ERR_KICKS = -8;           // "kicks cannot be negative"
const int CP_ERR_PIECES = -9;          // "the cells left lie in another piece of the region"

// Python compares points as tuples: x first, then y.
inline bool lex_less(const Pt& a, const Pt& b) { return a.x < b.x || (a.x == b.x && a.y < b.y); }

struct PtLess {
    bool operator()(const Pt& a, const Pt& b) const { return lex_less(a, b); }
};

struct PairLess {
    bool operator()(const std::pair<Pt, Pt>& a, const std::pair<Pt, Pt>& b) const {
        if (lex_less(a.first, b.first)) return true;
        if (lex_less(b.first, a.first)) return false;
        return lex_less(a.second, b.second);
    }
};

bool point_in_ring(const Pt& p, const std::vector<Pt>& ring) {
    bool inside = false;
    size_t n = ring.size();
    for (size_t i = 0; i < n; ++i) {
        const Pt& a = ring[i];
        const Pt& b = ring[(i + 1) % n];
        if ((a.y > p.y) != (b.y > p.y)) {
            double xi = a.x + (p.y - a.y) * (b.x - a.x) / (b.y - a.y);
            if (p.x < xi)
                inside = !inside;
        }
    }
    return inside;
}

std::vector<double> cut_params(const Pt& a, const Pt& b, const std::vector<std::pair<Pt, Pt>>& edges,
                               double tol) {
    double dx = b.x - a.x, dy = b.y - a.y;
    double L = norm(dx, dy);
    std::vector<double> ts = {0.0, 1.0};
    for (const auto& e : edges) {
        const Pt& p = e.first;
        const Pt& q = e.second;
        double ex = q.x - p.x, ey = q.y - p.y;
        double apx = p.x - a.x, apy = p.y - a.y;
        double denom = dx * ey - dy * ex;
        if (std::fabs(denom) > tol * L * norm(ex, ey)) {
            double t = (apx * ey - apy * ex) / denom;
            double u = (apx * dy - apy * dx) / denom;
            if (0.0 <= t && t <= 1.0 && 0.0 <= u && u <= 1.0)
                ts.push_back(t);
        } else if (std::fabs(apx * dy - apy * dx) <= tol * L) {
            const Pt* ends[2] = {&p, &q};
            for (const Pt* r : ends) {
                double t = ((r->x - a.x) * dx + (r->y - a.y) * dy) / (L * L);
                if (0.0 <= t && t <= 1.0)
                    ts.push_back(t);
            }
        }
    }
    std::sort(ts.begin(), ts.end());
    return ts;
}

inline Pt mid(const Pt& a, const Pt& b) { return {0.5 * (a.x + b.x), 0.5 * (a.y + b.y)}; }

bool foot_on_segment(const Pt& p, const Pt& a, const Pt& b, double tol, Pt& foot) {
    double dx = b.x - a.x, dy = b.y - a.y;
    double L2 = dx * dx + dy * dy;
    if (L2 == 0.0)
        return false;
    double t = ((p.x - a.x) * dx + (p.y - a.y) * dy) / L2;
    double slack = tol / std::sqrt(L2);
    if (t < -slack || t > 1.0 + slack)
        return false;
    t = std::min(std::max(t, 0.0), 1.0);
    foot = {a.x + t * dx, a.y + t * dy};
    return true;
}

std::vector<Pt> step_targets(const Pt& e, const std::pair<Pt, Pt>& line, double tol) {
    Pt foot;
    if (!foot_on_segment(e, line.first, line.second, tol, foot))
        return {};
    double gap = dist(e, foot);
    Pt m = mid(line.first, line.second);
    double toward = dist(foot, m);
    if (gap <= tol || toward <= tol)
        return {foot};
    double s = std::min(gap, toward) / toward;
    return {foot, {foot.x + s * (m.x - foot.x), foot.y + s * (m.y - foot.y)}};
}

// A set of cells, as the Python's frozensets: bit c for cell c.
struct Bits {
    std::vector<uint64_t> w;
    Bits() {}
    explicit Bits(size_t n) : w((n + 63) / 64, 0) {}
    void set(int c) { w[c >> 6] |= uint64_t(1) << (c & 63); }
    bool disjoint(const Bits& o) const {
        for (size_t i = 0; i < w.size(); ++i)
            if (w[i] & o.w[i])
                return false;
        return true;
    }
    bool operator==(const Bits& o) const { return w == o.w; }
    bool any() const {
        for (uint64_t x : w)
            if (x)
                return true;
        return false;
    }
};

struct Piece {
    double length;
    Bits cells;
};
typedef std::vector<Piece> Pieces;

inline double shown(const Pieces& pieces, const Bits& hidden) {
    double s = 0.0;
    for (const Piece& p : pieces)
        if (p.cells.disjoint(hidden))
            s += p.length;
    return s;
}

// shown, snapped to 2^-30 of a unit as the Python's search does (_VIS_GRID):
// the same stretch measured off two segments differs in the last bits, and
// that noise must not decide between ways.
inline double shown_snapped(const Pieces& pieces, const Bits& hidden) {
    double s = shown(pieces, hidden);
    if (s != 0.0)
        s = std::floor(s * 1073741824.0 + 0.5) / 1073741824.0;
    return s;
}

Pieces merge_pieces(const std::vector<const Pieces*>& runs) {
    Pieces out;
    for (const Pieces* pieces : runs)
        for (const Piece& p : *pieces) {
            if (!out.empty() && out.back().cells == p.cells)
                out.back().length += p.length;
            else
                out.push_back(p);
        }
    return out;
}

struct Cost {
    double vis, len;
    bool operator<(const Cost& o) const { return vis < o.vis || (vis == o.vis && len < o.len); }
    Cost operator+(const Cost& o) const { return {vis + o.vis, len + o.len}; }
};

// A cost or nothing, as the Python's None.
struct OptCost {
    bool ok = false;
    Cost c{0.0, 0.0};
};

// A link of the search graph. via: the points a folded run passes through,
// in the link's own direction; rev reads them backwards.
struct Link {
    int v;
    double len;
    int pieces;
    int via;   // -1 for none
    bool rev;
};

struct SearchOut {
    std::vector<OptCost> dist;
    std::vector<Link> prev;
    std::vector<int> prev_u;
};

// _search: Dijkstra over a graph read through nbrs(u, f), f called for every
// link out of u in the Python's adjacency order; cost (visible, length).
// Stops once every target is settled, if any are given. Heap entries compare
// as the Python's (visible, length, node) tuples, so ties break the same way.
// relaxed, if given, gets every node whose links were read: hidden is read
// only through those links' pieces.
template <class Nbrs>
void search(int n, const Nbrs& nbrs, const std::vector<Pieces>& pool, int src, const Bits& hidden,
            const std::vector<int>& targets, SearchOut& out, std::vector<int>* relaxed = nullptr) {
    out.dist.assign(n, OptCost());
    out.prev.assign(n, Link{-1, 0.0, -1, -1, false});
    out.prev_u.assign(n, -1);
    out.dist[src].ok = true;
    struct Entry {
        double vis, len;
        int node;
    };
    auto worse = [](const Entry& a, const Entry& b) {
        if (a.vis != b.vis) return a.vis > b.vis;
        if (a.len != b.len) return a.len > b.len;
        return a.node > b.node;
    };
    std::vector<Entry> heap;
    heap.push_back({0.0, 0.0, src});
    std::vector<char> is_target(n, 0);
    int left = 0;
    for (int t : targets)
        if (!is_target[t]) {
            is_target[t] = 1;
            ++left;
        }
    while (!heap.empty()) {
        std::pop_heap(heap.begin(), heap.end(), worse);
        Entry top = heap.back();
        heap.pop_back();
        int u = top.node;
        Cost here{top.vis, top.len};
        if (out.dist[u].c < here)
            continue;
        if (left && is_target[u]) {
            is_target[u] = 0;
            if (--left == 0)
                break;
        }
        if (relaxed)
            relaxed->push_back(u);
        nbrs(u, [&](const Link& l) {
            Cost nd{here.vis + shown_snapped(pool[l.pieces], hidden), here.len + l.len};
            if (!out.dist[l.v].ok || nd < out.dist[l.v].c) {
                out.dist[l.v].ok = true;
                out.dist[l.v].c = nd;
                out.prev[l.v] = l;
                out.prev_u[l.v] = u;
                heap.push_back({nd.vis, nd.len, l.v});
                std::push_heap(heap.begin(), heap.end(), worse);
            }
        });
    }
}

std::vector<Pt> walk_back(const std::vector<Pt>& nodes, const std::vector<std::vector<Pt>>& vias,
                          const SearchOut& s, int dst) {
    std::vector<Pt> path = {nodes[dst]};
    int u = dst;
    while (s.prev_u[u] != -1) {
        const Link& l = s.prev[u];
        if (l.via >= 0) {
            const std::vector<Pt>& via = vias[l.via];
            // The Python extends by reversed(via), via in the link's direction.
            if (!l.rev)
                path.insert(path.end(), via.rbegin(), via.rend());
            else
                path.insert(path.end(), via.begin(), via.end());
        }
        u = s.prev_u[u];
        path.push_back(nodes[u]);
    }
    std::reverse(path.begin(), path.end());
    return path;
}

}  // namespace
