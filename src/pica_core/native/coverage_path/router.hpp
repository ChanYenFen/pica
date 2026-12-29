// coverage_path/router.hpp
// Part of coverage_path.cpp, which includes the parts in order and is
// the only file that does: hence the anonymous namespace.
// The travel graph: coverage_path._Router.

#pragma once

#include "travel.hpp"

namespace {

struct Attachment {
    int node;
    double len;
    int pieces;
    int via;  // the points between, from the end toward the node; -1 for none
};

// _bands: a ring's edges bucketed by y, so a crossing count looks at the
// edges of one band only. _in_banded_ring gives _point_in_ring's answer.
struct Bands {
    double y0, h;
    std::vector<std::vector<std::array<double, 4>>> buckets;
};

Bands make_bands(const std::vector<Pt>& ring) {
    size_t n = ring.size();
    double y0 = ring[0].y, y1 = ring[0].y;
    for (const Pt& v : ring) {
        y0 = std::min(y0, v.y);
        y1 = std::max(y1, v.y);
    }
    int count = std::max(1, (int)std::sqrt((double)n));
    double h = y1 > y0 ? (y1 - y0) / count : 1.0;
    Bands out{y0, h, std::vector<std::vector<std::array<double, 4>>>(count)};
    for (size_t i = 0; i < n; ++i) {
        const Pt& a = ring[i];
        const Pt& b = ring[(i + 1) % n];
        int lo = std::min((int)((std::min(a.y, b.y) - y0) / h), count - 1);
        int hi = std::min((int)((std::max(a.y, b.y) - y0) / h), count - 1);
        for (int k = lo; k <= hi; ++k)
            out.buckets[k].push_back({a.x, a.y, b.x, b.y});
    }
    return out;
}

bool in_banded_ring(const Pt& p, const Bands& bd) {
    int nb = (int)bd.buckets.size();
    int k = p.y >= bd.y0 ? (int)((p.y - bd.y0) / bd.h) : -1;
    if (k < 0 || k >= nb) {
        if (k == nb && p.y - bd.y0 <= bd.h * nb)
            k -= 1;
        else
            return false;  // no edge spans y, so no crossing
    }
    bool inside = false;
    for (const auto& e : bd.buckets[k]) {
        double xa = e[0], ya = e[1], xb = e[2], yb = e[3];
        if ((ya > p.y) != (yb > p.y)) {
            double xi = xa + (p.y - ya) * (xb - xa) / (yb - ya);
            if (p.x < xi)
                inside = !inside;
        }
    }
    return inside;
}

// _sq: squared distance, multiplied out.
inline double sq(const Pt& a, const Pt& b) {
    double dx = a.x - b.x, dy = a.y - b.y;
    return dx * dx + dy * dy;
}

// _along_to_mid: the way from p, on line, along it to the line's midpoint:
// p, the line's points between, the midpoint. False if p is not on it.
bool along_to_mid(const Pt& p, const std::vector<Pt>& line, double tol, std::vector<Pt>& way) {
    Pt m = line_mid(line);
    int i = -1, j = -1;
    for (size_t s = 0; s + 1 < line.size() && i < 0; ++s)
        if (on_segment(p, line[s], line[s + 1], tol))
            i = (int)s;
    for (size_t s = 0; s + 1 < line.size() && j < 0; ++s)
        if (on_segment(m, line[s], line[s + 1], tol))
            j = (int)s;
    if (i < 0 || j < 0)
        return false;
    std::vector<Pt> between;
    if (i < j)
        between.assign(line.begin() + i + 1, line.begin() + j + 1);
    else if (i > j)
        for (int s = i; s > j; --s)
            between.push_back(line[s]);
    between.push_back(m);
    way.assign(1, p);
    for (const Pt& q : between)
        if (!same(q, way.back(), tol))
            way.push_back(q);
    return way.size() > 1;
}

// A join along the boundary (_side_joins): its length, the two cells it
// is the fill's step between, and the ring's points between its ends.
struct Join {
    double len;
    Bits both;
    std::vector<Pt> via;
};

// costs' memo: a slot per (start, cell), each holding the answers by
// hidden set. Looked up by the hidden set's words, without copying them.
struct SlotKey {
    double x, y;
    int cell;
    bool operator==(const SlotKey& o) const { return x == o.x && y == o.y && cell == o.cell; }
};

struct SlotKeyHash {
    size_t operator()(const SlotKey& k) const {
        std::hash<double> hd;
        size_t h = hd(k.x) * 1000003u ^ hd(k.y);
        return h * 1000003u ^ (size_t)k.cell;
    }
};

struct WordsHash {
    size_t operator()(const std::vector<uint64_t>& w) const {
        size_t h = 0;
        for (uint64_t x : w)
            h = h * 1000003u ^ std::hash<uint64_t>()(x);
        return h;
    }
};

typedef std::array<OptCost, 4> Row4;

struct Router {
    double tol;
    const std::vector<Fill>& fills;
    size_t ncells;
    std::vector<std::vector<Pt>> region;
    std::vector<Pt> nodes;
    std::vector<std::vector<Link>> adj;     // before contraction
    std::vector<std::vector<Link>> cadj;    // after
    std::vector<std::vector<Link>> folded;  // node -> links toward both ends
    std::vector<char> is_folded;
    std::vector<std::vector<Pt>> vias;
    std::vector<Pieces> pool;
    std::map<std::pair<Pt, Pt>, int, PairLess> piece_ids;
    std::set<std::pair<Pt, Pt>, PairLess> hop_keys;  // segments whose pieces are a hop's single piece
    std::map<Pt, std::vector<Attachment>, PtLess> attached;
    std::map<Pt, std::vector<int>, PtLess> hops;
    std::map<Pt, std::vector<int>, PtLess> drops;          // walk end -> foot nodes
    std::map<std::pair<int, int>, std::vector<int>> line_feet;  // (cell, line) -> foot nodes
    std::vector<int> hung;  // foot node made for the drops -> the midpoint it hangs from, or -1
    std::map<int, std::vector<int>> ways_up, ways_down;
    struct Mid {
        int node, cell, line;
    };
    std::vector<Mid> mids;
    std::vector<Pt> outline_corners;
    std::vector<Pt> corners_by_y;  // sorted by y, so a segment meets only those in its y-range
    std::vector<double> corner_ys;
    struct Box {
        double x0, y0, x1, y1;
    };
    std::vector<Box> boxes;
    struct BoxEdge {
        Pt p, q;
        Box b;
    };
    std::vector<std::vector<BoxEdge>> edges;
    // _EdgeGrid: a cell's edges on a grid of about sqrt(n) by sqrt(n), each
    // listed in every square its box meets. An edge whose box meets a query
    // box shares a point with it, and that point's square is among both
    // (a square never decreases as x or y does), so near() meets every
    // edge a test over all of them would keep, once each, in no order.
    struct EdgeGrid {
        double x0 = 0.0, y0 = 0.0, w = 1.0, h = 1.0;
        int k = 1;
        std::vector<std::vector<int>> squares;
        mutable std::vector<unsigned> stamp;  // stamp[i] == now: edge i met in this query
        mutable unsigned now = 0;

        explicit EdgeGrid(const std::vector<BoxEdge>& es) {
            k = std::max(1, (int)std::sqrt((double)es.size()));
            double x1 = 0.0, y1 = 0.0;
            if (!es.empty()) {
                x0 = es[0].b.x0; y0 = es[0].b.y0; x1 = es[0].b.x1; y1 = es[0].b.y1;
                for (const BoxEdge& e : es) {
                    x0 = std::min(x0, e.b.x0); y0 = std::min(y0, e.b.y0);
                    x1 = std::max(x1, e.b.x1); y1 = std::max(y1, e.b.y1);
                }
            }
            w = x1 > x0 ? (x1 - x0) / k : 1.0;
            h = y1 > y0 ? (y1 - y0) / k : 1.0;
            squares.assign((size_t)k * k, {});
            stamp.assign(es.size(), 0);
            for (size_t i = 0; i < es.size(); ++i)
                for (int r = square(es[i].b.y0, y0, h); r <= square(es[i].b.y1, y0, h); ++r)
                    for (int c = square(es[i].b.x0, x0, w); c <= square(es[i].b.x1, x0, w); ++c)
                        squares[(size_t)r * k + c].push_back((int)i);
        }
        // The column (or row) of coordinate v, clamped to the grid: _square.
        int square(double v, double v0, double size) const {
            double f = (v - v0) / size;
            return f < 0.0 ? 0 : (f >= k ? k - 1 : (int)f);
        }
        // f(edge) for every edge of es whose box meets q, until f returns
        // true; returns whether it did.
        template <class F>
        bool any_near(const std::vector<BoxEdge>& es, const Box& q, F f) const {
            auto meets = [&](const BoxEdge& e) {
                return e.b.x0 <= q.x1 && q.x0 <= e.b.x1 && e.b.y0 <= q.y1 && q.y0 <= e.b.y1;
            };
            if (++now == 0) {  // wrapped: clear the stamps
                std::fill(stamp.begin(), stamp.end(), 0u);
                now = 1;
            }
            int c0 = square(q.x0, x0, w), c1 = square(q.x1, x0, w);
            for (int r = square(q.y0, y0, h); r <= square(q.y1, y0, h); ++r)
                for (int c = c0; c <= c1; ++c)
                    for (int i : squares[(size_t)r * k + c]) {
                        if (stamp[i] == now)
                            continue;
                        stamp[i] = now;
                        if (meets(es[i]) && f(es[i]))
                            return true;
                    }
            return false;
        }
    };
    std::vector<EdgeGrid> grids;  // per cell, over edges[c]
    mutable std::vector<std::pair<Pt, Pt>> near_buf;  // cut_spans' edges, kept between calls
    std::vector<Bands> bands;  // per cell, for contains
    // on_boundary: the rings' edges bucketed by y, as the Python's.
    double ob_ylo = 0.0, ob_yhi = 0.0, ob_band = 1.0;
    int ob_count = 1;
    std::vector<std::vector<BoxEdge>> ob_buckets;
    std::map<std::pair<Pt, Pt>, char, PairLess> off_memo;  // segment -> stays off the boundary
    std::map<Pt, std::map<Pt, Join, PtLess>, PtLess> joins;
    std::vector<std::vector<int>> cell_nodes;  // per cell: its base-layer nodes
    std::vector<std::set<std::pair<int, int>>> cell_sees;  // per cell: (u, w) where u sees w
    const Decomposition* pending = nullptr;  // set until ensure_graph builds the base layer
    std::vector<int> pending_portal;         // its portal_node
    std::set<int> anchors;
    struct Seen {
        Bits read, state;
        Row4 costs;
    };
    struct Slot {
        std::unordered_map<std::vector<uint64_t>, Row4, WordsHash> exact;
        std::vector<Seen> seen;
    };
    std::unordered_map<SlotKey, Slot, SlotKeyHash> cost_memo;
    // _gaps, per (a, b) at a * ncells + b: gaps[d * 4 + e], exit walk d to entry walk e.
    std::vector<std::array<double, 16>> gaps;
    std::vector<char> have_gaps;
    // route's buffers, kept between calls.
    std::vector<std::vector<Link>> extra;
    std::vector<char> unfolded;
    std::vector<int> extra_used, unfolded_used, relaxed;
    SearchOut route_out;
    std::vector<Bits> pool_cells;  // pool_cells[i]: every cell pool[i]'s pieces lie in
    bool corners_built = false;
    std::vector<Pt> corner_verts;
    std::vector<std::vector<Link>> corner_adj;

    Router(const Decomposition& dec, const std::vector<Fill>& f, double t)
        : tol(t), fills(f), ncells(dec.cells.size()) {
        for (const Cell& c : dec.cells)
            region.push_back(c.outline);
        for (const auto& r : dec.rings)
            for (const Pt& v : r)
                outline_corners.push_back(v);
        corners_by_y = outline_corners;
        std::stable_sort(corners_by_y.begin(), corners_by_y.end(),
                         [](const Pt& a, const Pt& b) { return a.y < b.y; });
        for (const Pt& v : corners_by_y)
            corner_ys.push_back(v.y);
        for (const auto& ring : region)
            bands.push_back(make_bands(ring));
        for (const auto& ring : region) {
            double x0 = ring[0].x, y0 = ring[0].y, x1 = ring[0].x, y1 = ring[0].y;
            for (const Pt& v : ring) {
                x0 = std::min(x0, v.x); y0 = std::min(y0, v.y);
                x1 = std::max(x1, v.x); y1 = std::max(y1, v.y);
            }
            boxes.push_back({x0 - tol, y0 - tol, x1 + tol, y1 + tol});
            std::vector<BoxEdge> es;
            for (size_t i = 0; i < ring.size(); ++i) {
                const Pt& p = ring[i];
                const Pt& q = ring[(i + 1) % ring.size()];
                es.push_back({p, q, {std::min(p.x, q.x) - tol, std::min(p.y, q.y) - tol,
                                     std::max(p.x, q.x) + tol, std::max(p.y, q.y) + tol}});
            }
            edges.push_back(es);
            grids.emplace_back(edges.back());
        }
        {
            // on_boundary's buckets: each edge in every band its padded box meets.
            std::vector<BoxEdge> boxed;
            for (const auto& r : dec.rings)
                for (size_t i = 0; i < r.size(); ++i) {
                    const Pt& p = r[i];
                    const Pt& q = r[(i + 1) % r.size()];
                    boxed.push_back({p, q, {std::min(p.x, q.x) - tol, std::min(p.y, q.y) - tol,
                                            std::max(p.x, q.x) + tol, std::max(p.y, q.y) + tol}});
                }
            if (!boxed.empty()) {
                ob_ylo = boxed[0].b.y0;
                ob_yhi = boxed[0].b.y1;
                for (const BoxEdge& e : boxed) {
                    ob_ylo = std::min(ob_ylo, e.b.y0);
                    ob_yhi = std::max(ob_yhi, e.b.y1);
                }
                ob_count = std::max(1, (int)std::sqrt((double)boxed.size()));
                ob_band = ob_yhi > ob_ylo ? (ob_yhi - ob_ylo) / ob_count : 1.0;
                ob_buckets.assign(ob_count, {});
                for (const BoxEdge& e : boxed) {
                    int lo = std::min((int)((e.b.y0 - ob_ylo) / ob_band), ob_count - 1);
                    int hi = std::min((int)((e.b.y1 - ob_ylo) / ob_band), ob_count - 1);
                    for (int k = lo; k <= hi; ++k)
                        ob_buckets[k].push_back(e);
                }
            }
        }
        auto on_boundary = [&](const Pt& p) { return this->on_boundary(p); };

        // Midline of each cell: its line midpoints, chained.
        std::map<int, int> first, last;
        std::map<int, std::vector<int>> chain;  // cell -> its midline nodes, bottom line first
        for (size_t c = 0; c < dec.cells.size(); ++c) {
            int prev_node = -1;
            for (size_t k = 0; k < fills[c].lines.size(); ++k) {
                Pt m = line_mid(fills[c].lines[k]);
                if (on_boundary(m))
                    continue;
                int node = add_node(m);
                mids.push_back({node, (int)c, (int)k});
                chain[(int)c].push_back(node);
                if (prev_node != -1)
                    link(prev_node, node);
                else
                    first[(int)c] = node;
                prev_node = node;
            }
            if (prev_node != -1) {
                last[(int)c] = prev_node;
                anchors.insert(first[(int)c]);
                anchors.insert(last[(int)c]);
            }
        }
        // Portals, and each cell's ways out up and down. A link into a cell
        // goes to the nearest midline node it can reach.
        auto link_in = [&](int node, int cell, bool from_top) {
            const std::vector<int>& nodes_in = chain[cell];
            int n = (int)nodes_in.size();
            for (int i = 0; i < n; ++i) {
                int target = nodes_in[from_top ? n - 1 - i : i];
                if (link(node, target))
                    return target;
            }
            return nodes_in[from_top ? n - 1 : 0];
        };
        std::vector<int> portal_node(dec.portals.size(), -1);
        for (size_t pi = 0; pi < dec.portals.size(); ++pi) {
            const Portal& p = dec.portals[pi];
            if (last.count(p.cell_a) && first.count(p.cell_b)) {
                int node = add_node(p.path.empty() ? mid(p.p0, p.p1) : line_mid(p.path));
                anchors.insert(node);
                portal_node[pi] = node;
                int below = link_in(node, p.cell_a, true);
                int above = link_in(node, p.cell_b, false);
                ways_up[p.cell_a].push_back(node);
                ways_up[p.cell_a].push_back(above);
                ways_down[p.cell_b].push_back(node);
                ways_down[p.cell_b].push_back(below);
            }
        }
        // Hops: the fill's own step across a portal, hidden by either cell.
        for (const Portal& p : dec.portals) {
            int below = p.cell_a, above = p.cell_b;
            if (!last.count(below) || !first.count(above))
                continue;
            struct Side {
                const std::vector<Pt>& ends;
                const std::vector<Pt>& line;
                int cell;
                bool from_top;
            };
            Side sides[2] = {{fills[below].lines.back(), fills[above].lines.front(), above, false},
                             {fills[above].lines.front(), fills[below].lines.back(), below, true}};
            for (const Side& s : sides) {
                const Pt* ends[2] = {&s.ends.front(), &s.ends.back()};
                for (const Pt* e : ends) {
                    for (const Pt& q : step_targets(*e, s.line, tol)) {
                        int step = pieces(*e, q);
                        if (step < 0)
                            continue;
                        Bits both(ncells);
                        both.set(below);
                        both.set(above);
                        double total = 0.0;
                        for (const Piece& pc : pool[step]) {
                            total += pc.length;
                            for (size_t i = 0; i < both.w.size(); ++i)
                                both.w[i] |= pc.cells.w[i];
                        }
                        std::pair<Pt, Pt> key = lex_less(q, *e) ? std::make_pair(q, *e) : std::make_pair(*e, q);
                        Pieces one;
                        one.push_back(Piece{total, both});
                        pool.push_back(one);
                        piece_ids[key] = (int)pool.size() - 1;
                        hop_keys.insert(key);
                        int node = add_node(q);
                        link_in(node, s.cell, s.from_top);
                        hops[*e].push_back(node);
                        anchors.insert(node);
                        break;
                    }
                }
            }
        }
        // Drops, as the Python's: from every walk end straight across the
        // rows, up and down, onto the first and last line of each other cell
        // the way reaches before it leaves the region or meets a corner.
        {
            std::map<Pt, int, PtLess> feet;
            std::map<std::pair<int, int>, int> mid_of;
            for (const Mid& m : mids)
                mid_of[{m.cell, m.line}] = m.node;
            std::vector<int> hop_nodes;
            for (const auto& h : hops)
                hop_nodes.insert(hop_nodes.end(), h.second.begin(), h.second.end());
            std::sort(hop_nodes.begin(), hop_nodes.end());
            std::map<Pt, int, PtLess> hop_at;  // the first made at each point
            for (int nd : hop_nodes)
                hop_at.emplace(nodes[nd], nd);
            std::vector<std::pair<int, int>> end_lines;
            for (size_t c = 0; c < fills.size(); ++c) {
                if (fills[c].lines.empty())
                    continue;
                end_lines.push_back({(int)c, 0});
                if (fills[c].lines.size() > 1)
                    end_lines.push_back({(int)c, (int)fills[c].lines.size() - 1});
            }
            struct Hit {
                double d;
                int cell, line;
                Pt foot;
            };
            for (size_t c = 0; c < fills.size(); ++c) {
                if (fills[c].lines.empty())
                    continue;
                std::vector<Pt> ends;
                for (int w = 0; w < 4; ++w) {
                    const Pt two[2] = {fills[c].walks[w].front(), fills[c].walks[w].back()};
                    for (const Pt& q : two) {
                        bool seen = false;
                        for (const Pt& o : ends)
                            if (o.x == q.x && o.y == q.y)
                                seen = true;
                        if (!seen)
                            ends.push_back(q);
                    }
                }
                for (const Pt& e : ends) {
                    std::vector<Hit> up, down;
                    for (const auto& cl : end_lines) {
                        if (cl.first == (int)c)
                            continue;
                        Pt foot, a, b;
                        if (!foot_on_line(e, fills[cl.first].lines[cl.second], tol, foot, a, b) ||
                            dist(e, foot) <= tol)
                            continue;
                        bool above = (b.x - a.x) * (e.y - a.y) - (b.y - a.y) * (e.x - a.x) > 0.0;
                        (above ? down : up).push_back({dist(e, foot), cl.first, cl.second, foot});
                    }
                    std::vector<Hit>* sides[2] = {&down, &up};
                    for (std::vector<Hit>* side : sides) {
                        std::stable_sort(side->begin(), side->end(),
                                         [](const Hit& x, const Hit& y) { return x.d < y.d; });
                        for (const Hit& h : *side) {
                            if (pieces(e, h.foot) < 0)
                                break;
                            auto m = mid_of.find({h.cell, h.line});
                            if (m == mid_of.end() || on_boundary(h.foot))
                                continue;
                            int node = -1;
                            auto f = feet.find(h.foot);
                            if (f != feet.end())
                                node = f->second;
                            if (node < 0) {
                                auto ha = hop_at.find(h.foot);
                                if (ha != hop_at.end())
                                    node = ha->second;
                            }
                            if (node < 0) {
                                if (pieces(h.foot, nodes[m->second]) < 0)
                                    continue;
                                node = add_node(h.foot);
                                link(node, m->second);
                                hung.resize(nodes.size(), -1);
                                hung[node] = m->second;
                            }
                            feet[h.foot] = node;
                            drops[e].push_back(node);
                            std::vector<int>& on_line = line_feet[{h.cell, h.line}];
                            if (std::find(on_line.begin(), on_line.end(), node) == on_line.end())
                                on_line.push_back(node);
                        }
                    }
                }
            }
        }
        side_joins(dec);
        // The base layer and the contraction wait for the first route, as
        // the Python's: a plan that routes nothing (one cell, no start)
        // never needs them. dec outlives the router (see plan in order.hpp).
        pending = &dec;
        pending_portal = portal_node;
    }

    // _ensure_graph: build the base layer and contract, once, before the
    // first route.
    void ensure_graph() {
        if (!pending)
            return;
        const Decomposition& dec = *pending;
        pending = nullptr;
        base_layer(dec, pending_portal);
        contract();
        pending_portal.clear();
    }

    bool on_boundary(const Pt& p) const {
        if (ob_buckets.empty() || p.y < ob_ylo || p.y > ob_yhi)
            return false;
        int k = std::min((int)((p.y - ob_ylo) / ob_band), ob_count - 1);
        for (const BoxEdge& e : ob_buckets[k])
            if (e.b.x0 <= p.x && p.x <= e.b.x1 && e.b.y0 <= p.y && p.y <= e.b.y1 &&
                on_segment(p, e.p, e.q, tol))
                return true;
        return false;
    }

    // _side_joins: joins along the boundary between neighbouring line ends
    // of two cells, the fill's own step, hidden while either is unfilled.
    void side_joins(const Decomposition& dec) {
        const auto& rings = dec.rings;
        struct E {
            double y0, y1;
            int r, i;
        };
        std::vector<E> es;
        for (size_t r = 0; r < rings.size(); ++r)
            for (size_t i = 0; i < rings[r].size(); ++i) {
                const Pt& a = rings[r][i];
                const Pt& b = rings[r][(i + 1) % rings[r].size()];
                es.push_back({std::min(a.y, b.y) - tol, std::max(a.y, b.y) + tol, (int)r, (int)i});
            }
        if (es.empty())
            return;
        double ylo = es[0].y0, yhi = es[0].y1;
        for (const E& e : es) {
            ylo = std::min(ylo, e.y0);
            yhi = std::max(yhi, e.y1);
        }
        int count = std::max(1, (int)std::sqrt((double)es.size()));
        double band = yhi > ylo ? (yhi - ylo) / count : 1.0;
        std::vector<std::vector<E>> buckets(count);
        for (const E& e : es) {
            int lo = std::min((int)((e.y0 - ylo) / band), count - 1);
            int hi = std::min((int)((e.y1 - ylo) / band), count - 1);
            for (int k = lo; k <= hi; ++k)
                buckets[k].push_back(e);
        }
        // Distance round each ring to each of its vertices.
        std::vector<std::vector<double>> acc(rings.size());
        std::vector<double> perimeter(rings.size(), 0.0);
        for (size_t r = 0; r < rings.size(); ++r) {
            double run = 0.0;
            for (size_t i = 0; i < rings[r].size(); ++i) {
                acc[r].push_back(run);
                run += dist(rings[r][i], rings[r][(i + 1) % rings[r].size()]);
            }
            perimeter[r] = run;
        }
        std::map<Pt, std::set<int>, PtLess> cells_of;  // line end -> the cells whose lines end there
        for (size_t c = 0; c < fills.size(); ++c)
            for (const auto& line : fills[c].lines) {
                cells_of[line.front()].insert((int)c);
                cells_of[line.back()].insert((int)c);
            }
        std::vector<std::vector<std::pair<double, Pt>>> on_ring(rings.size());
        for (const auto& ce : cells_of) {
            const Pt& p = ce.first;
            int k = std::min(std::max((int)((p.y - ylo) / band), 0), count - 1);
            for (const E& e : buckets[k]) {
                if (!(e.y0 <= p.y && p.y <= e.y1))
                    continue;
                const auto& ring = rings[e.r];
                const Pt& a = ring[e.i];
                const Pt& b = ring[(e.i + 1) % ring.size()];
                if (on_segment(p, a, b, tol)) {
                    on_ring[e.r].push_back({acc[e.r][e.i] + dist(a, p), p});
                    break;
                }
            }
        }
        for (size_t r = 0; r < rings.size(); ++r) {
            auto& ends = on_ring[r];
            if (ends.size() < 2)
                continue;
            std::sort(ends.begin(), ends.end(), [](const std::pair<double, Pt>& x, const std::pair<double, Pt>& y) {
                return x.first < y.first || (x.first == y.first && lex_less(x.second, y.second));
            });
            const auto& ring = rings[r];
            size_t n = ring.size();
            const std::vector<double>& ar = acc[r];
            for (size_t e = 0; e < ends.size(); ++e) {
                double s0 = ends[e].first, s1;
                Pt p = ends[e].second, q;
                if (e + 1 < ends.size()) {
                    s1 = ends[e + 1].first;
                    q = ends[e + 1].second;
                } else {
                    s1 = ends[0].first + perimeter[r];
                    q = ends[0].second;
                }
                const std::set<int>& cp = cells_of[p];
                const std::set<int>& cq = cells_of[q];
                if (same(p, q, tol) || cp.size() != 1 || cq.size() != 1 || *cp.begin() == *cq.begin())
                    continue;
                Bits both(ncells);
                both.set(*cp.begin());
                both.set(*cq.begin());
                // The ring's vertices strictly between, in order.
                size_t i = std::upper_bound(ar.begin(), ar.end(), s0) - ar.begin();
                size_t j = s1 <= perimeter[r]
                               ? std::lower_bound(ar.begin(), ar.end(), s1) - ar.begin()
                               : n + (std::lower_bound(ar.begin(), ar.end(), s1 - perimeter[r]) - ar.begin());
                std::vector<Pt> way = {p};
                for (size_t k = i; k < j; ++k) {
                    const Pt& v = ring[k % n];
                    if (!same(v, p, tol) && !same(v, q, tol))
                        way.push_back(v);
                }
                way.push_back(q);
                std::vector<int> steps;
                for (size_t k = 0; k + 1 < way.size(); ++k)
                    steps.push_back(pieces(way[k], way[k + 1]));
                bool ok = true;
                for (int pid : steps) {
                    if (pid < 0) {
                        ok = false;
                        break;
                    }
                    for (const Piece& pc : pool[pid])
                        for (size_t w = 0; w < both.w.size(); ++w)
                            if (pc.cells.w[w] & ~both.w[w])
                                ok = false;
                    if (!ok)
                        break;
                }
                if (!ok)
                    continue;
                double length = 0.0;
                for (size_t k = 0; k + 1 < way.size(); ++k) {
                    const Pt& a = way[k];
                    const Pt& b = way[k + 1];
                    std::pair<Pt, Pt> key = lex_less(b, a) ? std::make_pair(b, a) : std::make_pair(a, b);
                    Pieces one;
                    one.push_back(Piece{dist(a, b), both});
                    pool.push_back(one);
                    piece_ids[key] = (int)pool.size() - 1;
                    hop_keys.insert(key);
                    length += dist(a, b);
                }
                std::vector<Pt> via(way.begin() + 1, way.end() - 1);
                joins[p][q] = Join{length, both, via};
                std::reverse(via.begin(), via.end());
                joins[q][p] = Join{length, both, via};
            }
        }
    }

    // _base_layer: the geometry under the fill's own graph (see the Python).
    void base_layer(const Decomposition& dec, const std::vector<int>& portal_node) {
        std::vector<std::vector<int>> per_cell(dec.cells.size());
        for (const Mid& m : mids)
            per_cell[m.cell].push_back(m.node);
        std::vector<int> portal_pairs;  // the nodes, one per portal kept
        for (size_t pi = 0; pi < dec.portals.size(); ++pi) {
            const Portal& p = dec.portals[pi];
            int n = portal_node[pi];
            if (n < 0) {
                Pt m = p.path.empty() ? mid(p.p0, p.p1) : line_mid(p.path);
                if (on_boundary(m))
                    continue;
                n = add_node(m);
            }
            per_cell[p.cell_a].push_back(n);
            per_cell[p.cell_b].push_back(n);
            portal_pairs.push_back(n);
        }
        std::map<std::pair<int, int>, int> mid_of;
        for (const Mid& m : mids)
            mid_of[{m.cell, m.line}] = m.node;
        std::vector<std::pair<int, int>> end_lines;
        for (size_t c = 0; c < fills.size(); ++c) {
            if (fills[c].lines.empty())
                continue;
            end_lines.push_back({(int)c, 0});
            if (fills[c].lines.size() > 1)
                end_lines.push_back({(int)c, (int)fills[c].lines.size() - 1});
        }
        auto along = [&](int n, const Pt& q, int c, int k) {
            auto it = mid_of.find({c, k});
            if (it == mid_of.end() || it->second == n)
                return;
            int m = it->second;
            const std::vector<Pt>& line = fills[c].lines[k];
            if (line.size() <= 2 || same(q, nodes[m], tol)) {
                link(n, m);
                return;
            }
            std::vector<Pt> way;
            if (!along_to_mid(q, line, tol, way) || way.size() < 2)
                return;
            std::vector<int> chain = {n};
            for (size_t i = 1; i + 1 < way.size(); ++i)
                chain.push_back(add_node(way[i]));
            chain.push_back(m);
            for (size_t i = 0; i + 1 < chain.size(); ++i)
                link(chain[i], chain[i + 1]);
        };
        struct Hit {
            double d;
            int cell, line;
            Pt foot;
        };
        for (int n : portal_pairs) {
            Pt q = nodes[n];
            std::vector<Hit> up, down;
            for (const auto& cl : end_lines) {
                const std::vector<Pt>& line = fills[cl.first].lines[cl.second];
                if (on_line(q, line, tol)) {
                    along(n, q, cl.first, cl.second);
                    continue;
                }
                Pt foot, a, b;
                if (!foot_on_line(q, line, tol, foot, a, b) || dist(q, foot) <= tol)
                    continue;
                bool above = (b.x - a.x) * (q.y - a.y) - (b.y - a.y) * (q.x - a.x) > 0.0;
                (above ? down : up).push_back({dist(q, foot), cl.first, cl.second, foot});
            }
            std::vector<Hit>* sides[2] = {&down, &up};
            for (std::vector<Hit>* side : sides) {
                std::stable_sort(side->begin(), side->end(), [](const Hit& x, const Hit& y) { return x.d < y.d; });
                for (const Hit& h : *side) {
                    if (pieces(q, h.foot) < 0)
                        break;
                    if (!mid_of.count({h.cell, h.line}) || on_boundary(h.foot))
                        continue;
                    int f = add_node(h.foot);
                    link(n, f);
                    along(f, h.foot, h.cell, h.line);
                    break;
                }
            }
        }
        for (size_t c = 0; c < dec.cells.size(); ++c) {
            std::vector<Pt> ring = strip_closing(dec.cells[c].outline);
            double area = polygon_area(ring);
            int k = (int)ring.size();
            for (int i = 0; i < k; ++i) {
                const Pt& a = ring[(i - 1 + k) % k];
                const Pt& v = ring[i];
                const Pt& b = ring[(i + 1) % k];
                double cr = (v.x - a.x) * (b.y - v.y) - (v.y - a.y) * (b.x - v.x);
                bool reflex = area > 0 ? cr < -tol : cr > tol;
                if (!reflex || !on_boundary(v))
                    continue;  // a fill line's vertex, or no turn in
                Pt half;
                if (halfway(c, ring, i, area > 0, half))
                    per_cell[c].push_back(add_node(half));
            }
        }
        std::set<std::pair<int, int>> done;
        cell_nodes.assign(dec.cells.size(), {});
        cell_sees.assign(dec.cells.size(), {});
        for (size_t c = 0; c < dec.cells.size(); ++c) {
            std::vector<int>& ns = cell_nodes[c];
            std::set<int> in_ns;
            for (int x : per_cell[c])
                if (in_ns.insert(x).second)
                    ns.push_back(x);
            std::set<std::pair<int, int>>& sees = cell_sees[c];
            for (size_t i = 0; i < ns.size(); ++i)
                for (size_t j = i + 1; j < ns.size(); ++j) {
                    int u = ns[i], w = ns[j];
                    const Pt& a = nodes[u];
                    const Pt& b = nodes[w];
                    if (same(a, b, tol) || !sees_in(c, a, b))
                        continue;
                    if (!off_boundary(a, b))
                        continue;
                    sees.insert({u, w});
                    sees.insert({w, u});
                }
            // As the Python's: a blocking node lies in the circle on ab as
            // diameter, so only the nodes in its x-range (sorted by x,
            // bisected, padded far beyond rounding) are tested, distance
            // first, then whether both ends see it.
            std::vector<int> by_x = ns;
            std::stable_sort(by_x.begin(), by_x.end(),
                             [&](int p, int q) { return nodes[p].x < nodes[q].x; });
            std::vector<double> xs;
            xs.reserve(by_x.size());
            for (int x : by_x)
                xs.push_back(nodes[x].x);
            for (size_t i = 0; i < ns.size(); ++i)
                for (size_t j = i + 1; j < ns.size(); ++j) {
                    int u = ns[i], w = ns[j];
                    if (!sees.count({u, w}))
                        continue;
                    std::pair<int, int> key = u < w ? std::make_pair(u, w) : std::make_pair(w, u);
                    if (done.count(key))
                        continue;
                    const Pt& a = nodes[u];
                    const Pt& b = nodes[w];
                    double d2 = sq(a, b);
                    double mx = 0.5 * (a.x + b.x);
                    double r = 0.5 * std::sqrt(d2) * (1.0 + 1e-6) + 1e-9 * (1.0 + std::fabs(mx));
                    size_t lo = std::lower_bound(xs.begin(), xs.end(), mx - r) - xs.begin();
                    size_t hi = std::upper_bound(xs.begin(), xs.end(), mx + r) - xs.begin();
                    bool blocked = false;
                    for (size_t k = lo; k < hi; ++k) {
                        int x = by_x[k];
                        if (x != u && x != w && sq(a, nodes[x]) + sq(b, nodes[x]) < d2 &&
                            sees.count({u, x}) && sees.count({x, w})) {
                            blocked = true;
                            break;
                        }
                    }
                    if (blocked)
                        continue;
                    done.insert(key);
                    link(u, w);  // seen, so its pieces exist
                }
        }
    }

    // _halfway: halfway from corner i of cell c's outline to the first wall
    // the bisector into the cell meets; false if none, or not in the cell.
    bool halfway(size_t c, const std::vector<Pt>& ring, int i, bool ccw, Pt& out) const {
        int k = (int)ring.size();
        const Pt& a = ring[(i - 1 + k) % k];
        const Pt& v = ring[i];
        const Pt& b = ring[(i + 1) % k];
        auto left = [&](const Pt& p, const Pt& q) {
            double dx = q.x - p.x, dy = q.y - p.y;
            double L = norm(dx, dy);
            return ccw ? Pt{-dy / L, dx / L} : Pt{dy / L, -dx / L};
        };
        Pt n1 = left(a, v), n2 = left(v, b);
        double dx = n1.x + n2.x, dy = n1.y + n2.y;
        double L = norm(dx, dy);
        if (L <= 1e-12)
            return false;
        dx = dx / L;
        dy = dy / L;
        bool found = false;
        double best = 0.0;
        for (int j = 0; j < k; ++j) {
            if (j == i || (j + 1) % k == i)
                continue;
            const Pt& p = ring[j];
            const Pt& q = ring[(j + 1) % k];
            double ex = q.x - p.x, ey = q.y - p.y;
            double den = dx * ey - dy * ex;
            if (std::fabs(den) < 1e-15)
                continue;
            double wx = p.x - v.x, wy = p.y - v.y;
            double t = (wx * ey - wy * ex) / den;
            double u = (wx * dy - wy * dx) / den;
            if (t > tol && -1e-12 <= u && u <= 1 + 1e-12 && (!found || t < best)) {
                best = t;
                found = true;
            }
        }
        if (!found)
            return false;
        Pt pt{v.x + 0.5 * best * dx, v.y + 0.5 * best * dy};
        if (!contains(c, pt))
            return false;
        out = pt;
        return true;
    }

    // _off_boundary: ab stays in the region and no piece of it lies on the
    // boundary; remembered per segment, either way round.
    bool off_boundary(const Pt& a, const Pt& b) {
        std::pair<Pt, Pt> key = lex_less(b, a) ? std::make_pair(b, a) : std::make_pair(a, b);
        auto it = off_memo.find(key);
        if (it != off_memo.end())
            return it->second != 0;
        bool found = true;
        std::vector<Span> spans;
        if (!cut_spans(key.first, key.second, spans, false))
            found = false;
        else
            for (const Span& sp : spans) {
                double tm = 0.5 * (sp.t0 + sp.t1);
                const Pt& p = key.first;
                const Pt& q = key.second;
                if (on_boundary({p.x + tm * (q.x - p.x), p.y + tm * (q.y - p.y)})) {
                    found = false;
                    break;
                }
            }
        off_memo[key] = found ? 1 : 0;
        return found;
    }

    // _sees_in: ab lies in cell c: it crosses no edge of c and its middle is in c.
    bool sees_in(size_t c, const Pt& a, const Pt& b) const {
        double bx0 = std::min(a.x, b.x) - tol, by0 = std::min(a.y, b.y) - tol;
        double bx1 = std::max(a.x, b.x) + tol, by1 = std::max(a.y, b.y) + tol;
        bool crossed = grids[c].any_near(edges[c], {bx0, by0, bx1, by1}, [&](const BoxEdge& e) {
            const Pt& q0 = e.p;
            const Pt& q1 = e.q;
            double d1 = (q1.x - q0.x) * (a.y - q0.y) - (q1.y - q0.y) * (a.x - q0.x);
            double d2 = (q1.x - q0.x) * (b.y - q0.y) - (q1.y - q0.y) * (b.x - q0.x);
            double d3 = (b.x - a.x) * (q0.y - a.y) - (b.y - a.y) * (q0.x - a.x);
            double d4 = (b.x - a.x) * (q1.y - a.y) - (b.y - a.y) * (q1.x - a.x);
            return ((d1 > tol && d2 < -tol) || (d1 < -tol && d2 > tol)) &&
                   ((d3 > tol && d4 < -tol) || (d3 < -tol && d4 > tol));
        });
        return !crossed && contains(c, mid(a, b));
    }

    int add_node(const Pt& p) {
        nodes.push_back(p);
        adj.emplace_back();
        return (int)nodes.size() - 1;
    }

    bool link(int i, int j) {
        Pt a = nodes[i], b = nodes[j];
        int pid = pieces(a, b);
        if (pid < 0)
            return false;
        double len = dist(a, b);
        adj[i].push_back({j, len, pid, -1, false});
        adj[j].push_back({i, len, pid, -1, false});
        return true;
    }

    void contract() {
        int n = (int)nodes.size();
        // As the Python's: a foot made for the drops is left out, and
        // folded toward the midpoint it hangs from by its one link.
        hung.resize(n, -1);
        std::vector<Link> hang(n);
        for (int f = 0; f < n; ++f)
            if (hung[f] >= 0) {
                hang[f] = adj[f][0];
                adj[f].clear();
            }
        for (auto& a : adj)
            a.erase(std::remove_if(a.begin(), a.end(), [&](const Link& l) { return hung[l.v] >= 0; }),
                    a.end());
        std::vector<char> keep(n);
        for (int i = 0; i < n; ++i)
            keep[i] = adj[i].size() != 2 || anchors.count(i);
        cadj.assign(n, {});
        folded.assign(n, {});
        is_folded.assign(n, 0);
        for (int u = 0; u < n; ++u) {
            if (!keep[u])
                continue;
            for (size_t li = 0; li < adj[u].size(); ++li) {
                Link first_link = adj[u][li];
                std::vector<int> run;
                std::vector<double> lengths = {first_link.len};
                std::vector<int> runs = {first_link.pieces};
                int prev = u, cur = first_link.v;
                while (!keep[cur] && std::find(run.begin(), run.end(), cur) == run.end()) {
                    run.push_back(cur);
                    const Link* nxt = nullptr;
                    for (const Link& e : adj[cur])
                        if (e.v != prev) {
                            nxt = &e;
                            break;
                        }
                    if (!nxt)
                        break;
                    prev = cur;
                    cur = nxt->v;
                    lengths.push_back(nxt->len);
                    runs.push_back(nxt->pieces);
                }
                if (!keep[cur])
                    continue;
                std::vector<Pt> via;
                for (int x : run)
                    via.push_back(nodes[x]);
                double total = 0.0;
                for (double l : lengths)
                    total += l;
                int pid = merged(runs, runs.size());
                int vid = -1;
                if (!via.empty()) {
                    vias.push_back(via);
                    vid = (int)vias.size() - 1;
                }
                cadj[u].push_back({cur, total, pid, vid, false});
                for (size_t i = 0; i < run.size(); ++i) {
                    double part = 0.0;
                    for (size_t k = 0; k <= i; ++k)
                        part += lengths[k];
                    int spid = merged(runs, i + 1);
                    std::vector<Pt> back;
                    for (size_t k = i; k-- > 0;)
                        back.push_back(nodes[run[k]]);
                    int bvid = -1;
                    if (!back.empty()) {
                        vias.push_back(back);
                        bvid = (int)vias.size() - 1;
                    }
                    folded[run[i]].push_back({u, part, spid, bvid, false});
                    is_folded[run[i]] = 1;
                }
            }
        }
        for (int f = 0; f < n; ++f)
            if (hung[f] >= 0) {
                folded[f].push_back(hang[f]);
                is_folded[f] = 1;
            }
    }

    int merged(const std::vector<int>& runs, size_t count) {
        std::vector<const Pieces*> ptrs;
        for (size_t i = 0; i < count; ++i)
            ptrs.push_back(&pool[runs[i]]);
        Pieces m = merge_pieces(ptrs);
        pool.push_back(m);
        return (int)pool.size() - 1;
    }

    // Pieces of segment ab, as an index into pool, or -1 if it leaves the
    // region or runs through a corner; remembered either way round.
    int pieces(const Pt& a, const Pt& b) {
        std::pair<Pt, Pt> key = lex_less(b, a) ? std::make_pair(b, a) : std::make_pair(a, b);
        auto it = piece_ids.find(key);
        if (it != piece_ids.end())
            return it->second;
        int id = -1;
        Pieces out;
        if (cut_into_pieces(key.first, key.second, out)) {
            pool.push_back(out);
            id = (int)pool.size() - 1;
        }
        piece_ids[key] = id;
        return id;
    }

    bool contains(size_t c, const Pt& p) const {
        if (in_banded_ring(p, bands[c]))
            return true;
        return grids[c].any_near(edges[c], {p.x, p.y, p.x, p.y},
                                 [&](const BoxEdge& e) { return on_segment(p, e.p, e.q, tol); });
    }

    // cells_at(p).any(), without building the set.
    bool in_some_cell(const Pt& p) const {
        for (size_t c = 0; c < boxes.size(); ++c) {
            const Box& b = boxes[c];
            if (b.x0 <= p.x && p.x <= b.x1 && b.y0 <= p.y && p.y <= b.y1 && contains(c, p))
                return true;
        }
        return false;
    }

    Bits cells_at(const Pt& p) const {
        Bits out(ncells);
        for (size_t c = 0; c < boxes.size(); ++c) {
            const Box& b = boxes[c];
            if (b.x0 <= p.x && p.x <= b.x1 && b.y0 <= p.y && p.y <= b.y1 && contains(c, p))
                out.set((int)c);
        }
        return out;
    }

    struct Span {
        double t0, t1, length;
        Bits cells;
    };

    bool cut_into_pieces(const Pt& a, const Pt& b, Pieces& out) const {
        std::vector<Span> spans;
        if (!cut_spans(a, b, spans))
            return false;
        for (const Span& sp : spans)
            out.push_back({sp.length, sp.cells});
        return true;
    }

    // cut_into_pieces with where each piece lies, t along ab: _cut_spans.
    // Without cells, each span's cells are left empty (a span still needs
    // one cell, or the whole fails, as with them).
    bool cut_spans(const Pt& a, const Pt& b, std::vector<Span>& out, bool cells = true) const {
        if (!in_some_cell(a) || !in_some_cell(b))
            return false;
        double bx0 = std::min(a.x, b.x) - tol, by0 = std::min(a.y, b.y) - tol;
        double bx1 = std::max(a.x, b.x) + tol, by1 = std::max(a.y, b.y) + tol;
        size_t lo = std::lower_bound(corner_ys.begin(), corner_ys.end(), by0) - corner_ys.begin();
        size_t hi = std::upper_bound(corner_ys.begin(), corner_ys.end(), by1) - corner_ys.begin();
        for (size_t i = lo; i < hi; ++i) {
            const Pt& v = corners_by_y[i];
            if (bx0 <= v.x && v.x <= bx1 && by0 <= v.y && v.y <= by1 && !same(v, a, tol) &&
                !same(v, b, tol) && on_segment(v, a, b, tol))
                return false;
        }
        double dx = b.x - a.x, dy = b.y - a.y;
        double L = norm(dx, dy);
        if (L <= tol)
            return true;  // no pieces
        std::vector<std::pair<Pt, Pt>>& near = near_buf;
        near.clear();
        for (size_t c = 0; c < boxes.size(); ++c) {
            const Box& bb = boxes[c];
            if (bb.x0 <= bx1 && bx0 <= bb.x1 && bb.y0 <= by1 && by0 <= bb.y1)
                // In no particular order: cut_params sorts what it finds.
                grids[c].any_near(edges[c], {bx0, by0, bx1, by1}, [&](const BoxEdge& e) {
                    near.push_back({e.p, e.q});
                    return false;
                });
        }
        std::vector<double> ts = cut_params(a, b, near, tol);
        for (size_t i = 0; i + 1 < ts.size(); ++i) {
            double piece = (ts[i + 1] - ts[i]) * L;
            if (piece <= tol)
                continue;
            double tm = 0.5 * (ts[i] + ts[i + 1]);
            Pt m{a.x + tm * dx, a.y + tm * dy};
            if (!cells) {
                if (!in_some_cell(m))
                    return false;
                out.push_back({ts[i], ts[i + 1], piece, Bits()});
                continue;
            }
            Bits at = cells_at(m);
            if (!at.any())
                return false;
            out.push_back({ts[i], ts[i + 1], piece, at});
        }
        return true;
    }

    // The stretches of path that visible counts, as polylines, those that
    // meet joined: _Router.visible_parts.
    std::vector<std::vector<Pt>> visible_parts(const std::vector<Pt>& path, const Bits& hidden) {
        std::vector<std::vector<Pt>> parts;
        bool open = false;
        for (size_t i = 0; i + 1 < path.size(); ++i) {
            const Pt& a = path[i];
            const Pt& b = path[i + 1];
            int pid = pieces(a, b);
            if (pid < 0)
                continue;
            bool flipped = lex_less(b, a);
            std::pair<Pt, Pt> key = flipped ? std::make_pair(b, a) : std::make_pair(a, b);
            std::vector<std::pair<double, double>> spans;
            if (hop_keys.count(key)) {
                if (pool[pid][0].cells.disjoint(hidden))
                    spans.push_back({0.0, 1.0});
            } else {
                std::vector<Span> cut;
                cut_spans(key.first, key.second, cut);
                for (const Span& sp : cut)
                    if (sp.cells.disjoint(hidden))
                        spans.push_back({sp.t0, sp.t1});
                if (flipped) {
                    std::reverse(spans.begin(), spans.end());
                    for (auto& sp : spans)
                        sp = {1.0 - sp.second, 1.0 - sp.first};
                }
            }
            double dx = b.x - a.x, dy = b.y - a.y;
            for (const auto& sp : spans) {
                Pt p0 = sp.first == 0.0 ? a : Pt{a.x + sp.first * dx, a.y + sp.first * dy};
                Pt p1 = sp.second == 1.0 ? b : Pt{a.x + sp.second * dx, a.y + sp.second * dy};
                if (open && same(parts.back().back(), p0, tol)) {
                    parts.back().push_back(p1);
                } else {
                    parts.push_back({p0, p1});
                    open = true;
                }
            }
        }
        return parts;
    }

    double visible(const std::vector<Pt>& path, const Bits& hidden) {
        double s = 0.0;
        for (size_t i = 0; i + 1 < path.size(); ++i) {
            int pid = pieces(path[i], path[i + 1]);
            if (pid >= 0)
                s += shown(pool[pid], hidden);
        }
        return s;
    }

    const std::vector<Attachment>& attach(const Pt& p) {
        auto it = attached.find(p);
        if (it != attached.end())
            return it->second;
        std::vector<Attachment> found = find_attachments(p);
        return attached[p] = found;
    }

    std::vector<Attachment> find_attachments(const Pt& p) {
        ensure_graph();
        std::vector<int> targets;
        auto h = hops.find(p);
        if (h != hops.end())
            targets = h->second;
        auto dr = drops.find(p);
        if (dr != drops.end())
            targets.insert(targets.end(), dr->second.begin(), dr->second.end());
        for (size_t c = 0; c < fills.size(); ++c) {
            const auto& lines = fills[c].lines;
            for (size_t k = 0; k < lines.size(); ++k) {
                if (!on_line(p, lines[k], tol))
                    continue;
                if (k == lines.size() - 1) {
                    auto w = ways_up.find((int)c);
                    if (w != ways_up.end())
                        targets.insert(targets.end(), w->second.begin(), w->second.end());
                }
                if (k == 0) {
                    auto w = ways_down.find((int)c);
                    if (w != ways_down.end())
                        targets.insert(targets.end(), w->second.begin(), w->second.end());
                }
                auto lf = line_feet.find({(int)c, (int)k});
                if (lf != line_feet.end())
                    targets.insert(targets.end(), lf->second.begin(), lf->second.end());
            }
        }
        for (const Mid& m : mids) {
            if (on_line(p, fills[m.cell].lines[m.line], tol))
                targets.push_back(m.node);
        }
        // The end also joins the base layer, as one more node of its cells,
        // by the same Gabriel rule.
        Bits at = cells_at(p);
        for (size_t c = 0; c < ncells; ++c) {
            if (!((at.w[c >> 6] >> (c & 63)) & 1))
                continue;
            std::vector<int> seen_nodes;
            for (int node : cell_nodes[c])
                if (!same(p, nodes[node], tol) && off_boundary(p, nodes[node]))
                    seen_nodes.push_back(node);
            const std::set<std::pair<int, int>>& sees = cell_sees[c];
            for (int x : seen_nodes) {
                const Pt& q = nodes[x];
                double d2 = sq(p, q);
                bool blocked = false;
                for (int w : seen_nodes)
                    if (w != x && sees.count({w, x}) && sq(p, nodes[w]) + sq(q, nodes[w]) < d2) {
                        blocked = true;
                        break;
                    }
                if (!blocked)
                    targets.push_back(x);
            }
        }
        std::vector<Attachment> out;
        std::set<int> seen;
        for (int node : targets) {
            if (!seen.insert(node).second)
                continue;
            int pid = pieces(p, nodes[node]);
            if (pid >= 0)
                out.push_back({node, dist(p, nodes[node]), pid, -1});
        }
        // And along its own line to the line's midpoint, the line's points
        // riding on the link as via.
        for (const Mid& m : mids) {
            const std::vector<Pt>& line = fills[m.cell].lines[m.line];
            if (line.size() <= 2 || !on_line(p, line, tol))
                continue;
            std::vector<Pt> way;
            if (!along_to_mid(p, line, tol, way))
                continue;
            std::vector<int> runs;
            bool ok = true;
            for (size_t i = 0; i + 1 < way.size(); ++i) {
                int pid = pieces(way[i], way[i + 1]);
                if (pid < 0)
                    ok = false;
                runs.push_back(pid);
            }
            if (!ok)
                continue;
            double len = 0.0;
            for (size_t i = 0; i + 1 < way.size(); ++i)
                len += dist(way[i], way[i + 1]);
            int vid = -1;
            if (way.size() > 2) {
                vias.push_back(std::vector<Pt>(way.begin() + 1, way.end() - 1));
                vid = (int)vias.size() - 1;
            }
            out.push_back({m.node, len, merged(runs, runs.size()), vid});
        }
        if (!out.empty())
            return out;
        std::vector<Mid> order = mids;
        std::stable_sort(order.begin(), order.end(), [&](const Mid& a, const Mid& b) {
            return dist(p, nodes[a.node]) < dist(p, nodes[b.node]);
        });
        for (const Mid& m : order) {
            int pid = pieces(p, nodes[m.node]);
            if (pid >= 0) {
                out.push_back({m.node, dist(p, nodes[m.node]), pid, -1});
                return out;
            }
        }
        return out;
    }

    // route: the cheapest travel from start to each goal. out_cost[g].ok is
    // false where the goal cannot be reached; paths are filled only when
    // out_paths is given.
    // read, if given, gets the cells whose hidden state the answer depends on.
    void route(const Pt& start, const std::vector<Pt>& goals, const Bits& hidden,
               std::vector<OptCost>& out_cost, std::vector<std::vector<Pt>>* out_paths,
               Bits* read = nullptr) {
        ensure_graph();
        int n0 = (int)nodes.size();
        int n = n0 + 1 + (int)goals.size();
        // The links added for this route, in buffers kept between routes:
        // extra[x] is cleared again for every x in extra_used before return.
        if ((int)extra.size() < n)
            extra.resize(n);
        if ((int)unfolded.size() < n0)
            unfolded.resize(n0, 0);
        extra_used.clear();
        unfolded_used.clear();
        auto add = [&](int x, const Link& l) {
            if (extra[x].empty())
                extra_used.push_back(x);
            extra[x].push_back(l);
        };
        auto unfold = [&](int x) {
            // A hung foot, then the midpoint it hangs from, as the Python's.
            while (x >= 0 && x < n0 && is_folded[x] && !unfolded[x]) {
                unfolded[x] = 1;
                unfolded_used.push_back(x);
                for (const Link& l : folded[x]) {
                    add(x, l);
                    add(l.v, {x, l.len, l.pieces, l.via, !l.rev});
                }
                x = hung[x];
            }
        };
        // An attachment's via runs from its end toward the node: read
        // forward from the start, backward into a goal.
        for (const Attachment& a : attach(start)) {
            unfold(a.node);
            add(n0, {a.node, a.len, a.pieces, a.via, false});
            add(a.node, {n0, a.len, a.pieces, a.via, true});
        }
        for (size_t g = 0; g < goals.size(); ++g) {
            for (const Attachment& a : attach(goals[g])) {
                unfold(a.node);
                add(a.node, {n0 + 1 + (int)g, a.len, a.pieces, a.via, true});
            }
            if (!same(start, goals[g], tol) && off_boundary(start, goals[g]))
                add(n0, {n0 + 1 + (int)g, dist(start, goals[g]), pieces(start, goals[g]), -1, false});
        }
        std::vector<int> targets;
        for (size_t g = 0; g < goals.size(); ++g)
            targets.push_back(n0 + 1 + (int)g);
        SearchOut& s = route_out;
        auto nbrs = [&](int u, const std::function<void(const Link&)>& f) {
            if (u < n0)
                for (const Link& l : cadj[u])
                    f(l);
            for (const Link& l : extra[u])
                f(l);
        };
        relaxed.clear();
        search(n, nbrs, pool, n0, hidden, targets, s, read ? &relaxed : nullptr);
        if (read) {
            while (pool_cells.size() < pool.size()) {  // every cell a link's pieces lie in
                Bits all(ncells);
                for (const Piece& p : pool[pool_cells.size()])
                    for (size_t i = 0; i < all.w.size(); ++i)
                        all.w[i] |= p.cells.w[i];
                pool_cells.push_back(all);
            }
            for (int u : relaxed)
                nbrs(u, [&](const Link& l) {
                    const Bits& c = pool_cells[l.pieces];
                    for (size_t i = 0; i < read->w.size(); ++i)
                        read->w[i] |= c.w[i];
                });
        }
        for (int x : extra_used)
            extra[x].clear();
        for (int x : unfolded_used)
            unfolded[x] = 0;
        out_cost.assign(goals.size(), OptCost());
        if (out_paths)
            out_paths->assign(goals.size(), {});
        // The path is the one laid, the graph's cheapest then shortcut, and
        // the cost is that path's, as the Python's.
        std::vector<Pt> all = nodes;
        all.push_back(start);
        all.insert(all.end(), goals.begin(), goals.end());
        for (size_t g = 0; g < goals.size(); ++g) {
            int t = n0 + 1 + (int)g;
            if (same(start, goals[g], tol)) {
                out_cost[g].ok = true;
                out_cost[g].c = {0.0, 0.0};
                if (out_paths)
                    (*out_paths)[g] = {start, goals[g]};
                continue;
            }
            const Join* join = nullptr;
            auto js = joins.find(start);
            if (js != joins.end()) {
                auto jg = js->second.find(goals[g]);
                if (jg != js->second.end())
                    join = &jg->second;
            }
            if (join) {
                // A join along the boundary goes first, laid as it is.
                if (read)
                    for (size_t i = 0; i < read->w.size(); ++i)
                        read->w[i] |= join->both.w[i];
                std::vector<Pt> path = {start};
                path.insert(path.end(), join->via.begin(), join->via.end());
                path.push_back(goals[g]);
                out_cost[g].ok = true;
                out_cost[g].c = {visible(path, hidden), join->len};
                if (out_paths)
                    (*out_paths)[g] = path;
                continue;
            }
            std::vector<Pt> path;
            if (s.dist[t].ok) {
                path = walk_back(all, vias, s, t);
            } else {
                if (read)  // the fallback reads it all
                    for (size_t c = 0; c < ncells; ++c)
                        read->set((int)c);
                if (!corner_route(start, goals[g], hidden, path).ok)
                    continue;
            }
            path = shortcut(path, hidden, read);
            double len = 0.0;
            for (size_t i = 0; i + 1 < path.size(); ++i)
                len += dist(path[i], path[i + 1]);
            out_cost[g].ok = true;
            out_cost[g].c = {visible(path, hidden), len};
            if (out_paths)
                (*out_paths)[g] = path;
        }
    }

    // floors: for each of cell's four entries, a length no travel from start
    // to it is shorter than, whatever is filled: the straight distance.
    std::array<double, 4> floors(const Pt& start, int cell, const Bits&) const {
        std::array<double, 4> out;
        for (int e = 0; e < 4; ++e)
            out[e] = dist(start, fills[cell].walks[e].front());
        return out;
    }

    // costs from start to the four entries of cell, remembered. As the
    // Python's: an answer is also kept with the cells its search read and
    // their hidden state then, and reused for any hidden set that agrees
    // on those cells, since the search would take the same steps.
    const Row4& costs(const Pt& start, int cell, const Bits& hidden) {
        Slot& slot = cost_memo[SlotKey{start.x + 0.0, start.y + 0.0, cell}];  // -0.0 hashes apart from 0.0
        auto it = slot.exact.find(hidden.w);
        if (it != slot.exact.end())
            return it->second;
        for (const Seen& sn : slot.seen) {
            bool same = true;
            for (size_t i = 0; i < hidden.w.size() && same; ++i)
                same = (hidden.w[i] & sn.read.w[i]) == sn.state.w[i];
            if (same)
                return slot.exact.emplace(hidden.w, sn.costs).first->second;
        }
        std::vector<Pt> goals;
        for (int d = 0; d < 4; ++d)
            goals.push_back(fills[cell].walks[d].front());
        std::vector<OptCost> out;
        Bits read(ncells);
        route(start, goals, hidden, out, nullptr, &read);
        Row4 arr = {out[0], out[1], out[2], out[3]};
        Bits state(ncells);
        for (size_t i = 0; i < state.w.size(); ++i)
            state.w[i] = hidden.w[i] & read.w[i];
        slot.seen.push_back({read, state, arr});
        return slot.exact.emplace(hidden.w, arr).first->second;
    }

    OptCost corner_route(const Pt& start, const Pt& goal, const Bits& hidden, std::vector<Pt>& path) {
        if (!corners_built) {
            corners_built = true;
            for (const auto& ring : region)
                for (const Pt& v : ring) {
                    bool dup = false;
                    for (const Pt& w : corner_verts)
                        if (same(v, w, tol)) {
                            dup = true;
                            break;
                        }
                    if (!dup)
                        corner_verts.push_back(v);
                }
            corner_adj.assign(corner_verts.size(), {});
            for (size_t i = 0; i < corner_verts.size(); ++i)
                for (size_t j = i + 1; j < corner_verts.size(); ++j) {
                    int pid = pieces(corner_verts[i], corner_verts[j]);
                    if (pid >= 0) {
                        double len = dist(corner_verts[i], corner_verts[j]);
                        corner_adj[i].push_back({(int)j, len, pid, -1, false});
                        corner_adj[j].push_back({(int)i, len, pid, -1, false});
                    }
                }
        }
        int nv = (int)corner_verts.size();
        std::vector<Pt> all = corner_verts;
        all.push_back(start);
        all.push_back(goal);
        int s = nv, g = nv + 1;
        std::vector<std::vector<Link>> extra(nv + 2);
        const int ends[2] = {s, g};
        for (int end : ends)
            for (int i = 0; i < nv; ++i) {
                int pid = pieces(all[end], corner_verts[i]);
                if (pid >= 0) {
                    double len = dist(all[end], corner_verts[i]);
                    extra[end].push_back({i, len, pid, -1, false});
                    extra[i].push_back({end, len, pid, -1, false});
                }
            }
        int direct = pieces(start, goal);
        if (direct >= 0)
            extra[s].push_back({g, dist(start, goal), direct, -1, false});
        SearchOut so;
        auto nbrs = [&](int u, const std::function<void(const Link&)>& f) {
            if (u < nv)
                for (const Link& l : corner_adj[u])
                    f(l);
            for (const Link& l : extra[u])
                f(l);
        };
        search(nv + 2, nbrs, pool, s, hidden, std::vector<int>(), so);
        if (!so.dist[g].ok)
            return OptCost();
        path = walk_back(all, vias, so, g);
        return so.dist[g];
    }

    // read, if given, gets the cells of every piece weighed: the answer
    // depends on their hidden state.
    std::vector<Pt> shortcut(const std::vector<Pt>& path, const Bits& hidden, Bits* read = nullptr) {
        auto seen = [&](int pid) {
            if (read && pid >= 0)
                for (const Piece& pc : pool[pid])
                    for (size_t i = 0; i < read->w.size(); ++i)
                        read->w[i] |= pc.cells.w[i];
            return pid;
        };
        std::vector<double> sh = {0.0};
        for (size_t i = 0; i + 1 < path.size(); ++i) {
            int pid = seen(pieces(path[i], path[i + 1]));
            sh.push_back(sh.back() + (pid >= 0 ? shown(pool[pid], hidden) : 0.0));
        }
        std::vector<Pt> out = {path[0]};
        size_t i = 0;
        while (i + 1 < path.size()) {
            size_t nxt = i + 1;
            double hop = dist(path[i], path[nxt]);
            for (size_t j = path.size() - 1; j > i + 1; --j) {
                if (dist(path[i], path[j]) >= hop)
                    continue;
                int pid = seen(pieces(path[i], path[j]));
                if (pid >= 0 && shown(pool[pid], hidden) <= sh[j] - sh[i] + tol) {
                    nxt = j;
                    break;
                }
            }
            // The goal replaces a point it coincides with rather than follow it.
            if (!same(path[nxt], out.back(), tol))
                out.push_back(path[nxt]);
            else if (nxt == path.size() - 1) {
                if (out.size() > 1)
                    out.back() = path[nxt];
                else
                    out.push_back(path[nxt]);
            }
            i = nxt;
        }
        return out;
    }
};

}  // namespace
