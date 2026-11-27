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
    struct Box {
        double x0, y0, x1, y1;
    };
    std::vector<Box> boxes;
    struct BoxEdge {
        Pt p, q;
        Box b;
    };
    std::vector<std::vector<BoxEdge>> edges;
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
        }
        std::vector<std::pair<Pt, Pt>> ring_edges;
        for (const auto& r : dec.rings)
            for (size_t i = 0; i < r.size(); ++i)
                ring_edges.push_back({r[i], r[(i + 1) % r.size()]});
        auto on_boundary = [&](const Pt& p) {
            for (const auto& e : ring_edges)
                if (on_segment(p, e.first, e.second, tol))
                    return true;
            return false;
        };

        // Midline of each cell: its line midpoints, chained.
        std::map<int, int> first, last;
        std::map<int, std::vector<int>> chain;  // cell -> its midline nodes, bottom line first
        for (size_t c = 0; c < dec.cells.size(); ++c) {
            int prev_node = -1;
            for (size_t k = 0; k < fills[c].lines.size(); ++k) {
                Pt m = mid(fills[c].lines[k].first, fills[c].lines[k].second);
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
        for (const Portal& p : dec.portals) {
            if (last.count(p.cell_a) && first.count(p.cell_b)) {
                int node = add_node(mid(p.p0, p.p1));
                anchors.insert(node);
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
                std::pair<Pt, Pt> ends, line;
                int cell;
                bool from_top;
            };
            Side sides[2] = {{fills[below].lines.back(), fills[above].lines.front(), above, false},
                             {fills[above].lines.front(), fills[below].lines.back(), below, true}};
            for (const Side& s : sides) {
                const Pt* ends[2] = {&s.ends.first, &s.ends.second};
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
                        const auto& line = fills[cl.first].lines[cl.second];
                        const Pt& a = line.first;
                        const Pt& b = line.second;
                        Pt foot;
                        if (!foot_on_segment(e, a, b, tol, foot) || dist(e, foot) <= tol)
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
        contract();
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
        if (point_in_ring(p, region[c]))
            return true;
        for (const BoxEdge& e : edges[c])
            if (e.b.x0 <= p.x && p.x <= e.b.x1 && e.b.y0 <= p.y && p.y <= e.b.y1 &&
                on_segment(p, e.p, e.q, tol))
                return true;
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
    bool cut_spans(const Pt& a, const Pt& b, std::vector<Span>& out) const {
        if (!cells_at(a).any() || !cells_at(b).any())
            return false;
        double bx0 = std::min(a.x, b.x) - tol, by0 = std::min(a.y, b.y) - tol;
        double bx1 = std::max(a.x, b.x) + tol, by1 = std::max(a.y, b.y) + tol;
        for (const Pt& v : outline_corners)
            if (bx0 <= v.x && v.x <= bx1 && by0 <= v.y && v.y <= by1 && !same(v, a, tol) &&
                !same(v, b, tol) && on_segment(v, a, b, tol))
                return false;
        double dx = b.x - a.x, dy = b.y - a.y;
        double L = norm(dx, dy);
        if (L <= tol)
            return true;  // no pieces
        std::vector<std::pair<Pt, Pt>> near;
        for (size_t c = 0; c < boxes.size(); ++c) {
            const Box& bb = boxes[c];
            if (bb.x0 <= bx1 && bx0 <= bb.x1 && bb.y0 <= by1 && by0 <= bb.y1)
                for (const BoxEdge& e : edges[c])
                    if (e.b.x0 <= bx1 && bx0 <= e.b.x1 && e.b.y0 <= by1 && by0 <= e.b.y1)
                        near.push_back({e.p, e.q});
        }
        std::vector<double> ts = cut_params(a, b, near, tol);
        for (size_t i = 0; i + 1 < ts.size(); ++i) {
            double piece = (ts[i + 1] - ts[i]) * L;
            if (piece <= tol)
                continue;
            double tm = 0.5 * (ts[i] + ts[i + 1]);
            Bits cells = cells_at({a.x + tm * dx, a.y + tm * dy});
            if (!cells.any())
                return false;
            out.push_back({ts[i], ts[i + 1], piece, cells});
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
                if (!on_segment(p, lines[k].first, lines[k].second, tol))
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
            const auto& line = fills[m.cell].lines[m.line];
            if (on_segment(p, line.first, line.second, tol))
                targets.push_back(m.node);
        }
        std::vector<Attachment> out;
        std::set<int> seen;
        for (int node : targets) {
            if (!seen.insert(node).second)
                continue;
            int pid = pieces(p, nodes[node]);
            if (pid >= 0)
                out.push_back({node, dist(p, nodes[node]), pid});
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
                out.push_back({m.node, dist(p, nodes[m.node]), pid});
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
        for (const Attachment& a : attach(start)) {
            unfold(a.node);
            add(n0, {a.node, a.len, a.pieces, -1, false});
            add(a.node, {n0, a.len, a.pieces, -1, false});
        }
        for (size_t g = 0; g < goals.size(); ++g) {
            for (const Attachment& a : attach(goals[g])) {
                unfold(a.node);
                add(a.node, {n0 + 1 + (int)g, a.len, a.pieces, -1, false});
            }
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
        std::vector<Pt> all;
        if (out_paths) {
            all = nodes;
            all.push_back(start);
            all.insert(all.end(), goals.begin(), goals.end());
        }
        for (size_t g = 0; g < goals.size(); ++g) {
            int t = n0 + 1 + (int)g;
            if (same(start, goals[g], tol)) {
                out_cost[g].ok = true;
                out_cost[g].c = {0.0, 0.0};
                if (out_paths)
                    (*out_paths)[g] = {start, goals[g]};
            } else if (s.dist[t].ok) {
                out_cost[g] = s.dist[t];
                if (out_paths)
                    (*out_paths)[g] = walk_back(all, vias, s, t);
            } else {
                if (read)  // the fallback reads it all
                    for (size_t c = 0; c < ncells; ++c)
                        read->set((int)c);
                std::vector<Pt> path;
                out_cost[g] = corner_route(start, goals[g], hidden, path);
                if (out_paths)
                    (*out_paths)[g] = path;
            }
        }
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

    std::vector<Pt> shortcut(const std::vector<Pt>& path, const Bits& hidden) {
        std::vector<double> sh = {0.0};
        for (size_t i = 0; i + 1 < path.size(); ++i) {
            int pid = pieces(path[i], path[i + 1]);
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
                int pid = pieces(path[i], path[j]);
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
