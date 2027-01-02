// coverage_path/order.hpp
// Part of coverage_path.cpp, which includes the parts in order and is
// the only file that does: hence the anonymous namespace.
// The order: the kicks' random numbers, the search over orders and walks,
// and coverage_path.plan.

#pragma once

#include "router.hpp"

namespace {

// --- the order ---------------------------------------------------------------

// Python's random.Random(0) and its sample(): the kicks must shake the order
// exactly as the reference does, or the two could not be compared.
struct PyRandom {
    uint32_t mt[624];
    int mti;
    explicit PyRandom(uint32_t seed) {
        // init_by_array with key [seed], as random.seed(int) does.
        init_genrand(19650218u);
        uint32_t key[1] = {seed};
        int i = 1, j = 0, k = 624;
        for (; k; --k) {
            mt[i] = (mt[i] ^ ((mt[i - 1] ^ (mt[i - 1] >> 30)) * 1664525u)) + key[j] + (uint32_t)j;
            ++i;
            ++j;
            if (i >= 624) {
                mt[0] = mt[623];
                i = 1;
            }
            if (j >= 1)
                j = 0;
        }
        for (k = 623; k; --k) {
            mt[i] = (mt[i] ^ ((mt[i - 1] ^ (mt[i - 1] >> 30)) * 1566083941u)) - (uint32_t)i;
            ++i;
            if (i >= 624) {
                mt[0] = mt[623];
                i = 1;
            }
        }
        mt[0] = 0x80000000u;
        mti = 624;
    }
    void init_genrand(uint32_t s) {
        mt[0] = s;
        for (mti = 1; mti < 624; ++mti)
            mt[mti] = 1812433253u * (mt[mti - 1] ^ (mt[mti - 1] >> 30)) + (uint32_t)mti;
    }
    uint32_t genrand() {
        static const uint32_t mag01[2] = {0u, 0x9908b0dfu};
        uint32_t y;
        if (mti >= 624) {
            int kk;
            for (kk = 0; kk < 624 - 397; ++kk) {
                y = (mt[kk] & 0x80000000u) | (mt[kk + 1] & 0x7fffffffu);
                mt[kk] = mt[kk + 397] ^ (y >> 1) ^ mag01[y & 1u];
            }
            for (; kk < 623; ++kk) {
                y = (mt[kk] & 0x80000000u) | (mt[kk + 1] & 0x7fffffffu);
                mt[kk] = mt[kk + (397 - 624)] ^ (y >> 1) ^ mag01[y & 1u];
            }
            y = (mt[623] & 0x80000000u) | (mt[0] & 0x7fffffffu);
            mt[623] = mt[396] ^ (y >> 1) ^ mag01[y & 1u];
            mti = 0;
        }
        y = mt[mti++];
        y ^= (y >> 11);
        y ^= (y << 7) & 0x9d2c5680u;
        y ^= (y << 15) & 0xefc60000u;
        y ^= (y >> 18);
        return y;
    }
    int randbelow(int n) {  // _randbelow_with_getrandbits, n < 2**31
        int k = 0;
        while ((1LL << k) <= n)
            ++k;  // n.bit_length()
        uint32_t r = genrand() >> (32 - k);
        while ((long long)r >= n)
            r = genrand() >> (32 - k);
        return (int)r;
    }
    // sample(range(lo, lo + n), 3)
    std::vector<int> sample3(int lo, int n) {
        std::vector<int> result(3);
        if (n <= 21) {
            std::vector<int> pool(n);
            for (int i = 0; i < n; ++i)
                pool[i] = lo + i;
            for (int i = 0; i < 3; ++i) {
                int j = randbelow(n - i);
                result[i] = pool[j];
                pool[j] = pool[n - i - 1];
            }
        } else {
            std::set<int> selected;
            for (int i = 0; i < 3; ++i) {
                int j = randbelow(n);
                while (selected.count(j))
                    j = randbelow(n);
                selected.insert(j);
                result[i] = lo + j;
            }
        }
        return result;
    }
};

struct TableRow {
    Row4 cost;
    std::array<int, 4> came_from;
};

inline bool better(const Cost& a, const Cost& b, double tol) {
    return a.vis < b.vis - tol || (a.vis <= b.vis + tol && a.len < b.len - tol);
}

// The search, over Router's table or OutsideRouter's: both answer costs(exit,
// cell, hidden) with the cell's four walks, and keep gaps for it.
template <class R>
struct Planner {
    R& router;
    const std::vector<Fill>& fills;
    const Pt* start;
    double tol;

    Bits bits_of(const std::vector<int>& cells, size_t from) const {
        Bits b(router.ncells);
        for (size_t i = from; i < cells.size(); ++i)
            b.set(cells[i]);
        return b;
    }

    // _row; cut_best/cut_rest as the Python's cut: cut_rest[dp] a floor on
    // everything after leaving cells[k - 1] walked dp, not ok if nothing can follow.
    TableRow row(const std::vector<int>& cells, size_t k, const Row4* prev, const Cost* cut_best,
                 const Row4* cut_rest) {
        TableRow out;
        out.came_from = {0, 0, 0, 0};
        if (k == 0) {
            if (!start) {
                for (int d = 0; d < 4; ++d) {
                    out.cost[d].ok = true;
                    out.cost[d].c = {0.0, 0.0};
                }
            } else {
                out.cost = router.costs(*start, cells[0], bits_of(cells, 0));
            }
            return out;
        }
        Bits hidden = bits_of(cells, k);
        for (int dp = 0; dp < 4; ++dp) {
            if (!(*prev)[dp].ok)
                continue;
            if (cut_best) {
                const OptCost& rest = (*cut_rest)[dp];
                if (!rest.ok)
                    continue;
                Cost bound = (*prev)[dp].c + rest.c;
                if (!better(bound, *cut_best, tol))
                    continue;
            }
            Row4 step = router.costs(fills[cells[k - 1]].walks[dp].back(), cells[k], hidden);
            for (int d = 0; d < 4; ++d) {
                if (!step[d].ok)
                    continue;
                Cost total = (*prev)[dp].c + step[d].c;
                if (!out.cost[d].ok || total < out.cost[d].c) {
                    out.cost[d].ok = true;
                    out.cost[d].c = total;
                    out.came_from[d] = dp;
                }
            }
        }
        return out;
    }

    std::vector<TableRow> forward(const std::vector<int>& cells, const std::vector<TableRow>* table = nullptr,
                                  size_t lo = 0) {
        std::vector<TableRow> out;
        if (table)
            out.assign(table->begin(), table->begin() + std::min(lo, table->size()));
        for (size_t k = out.size(); k < cells.size(); ++k) {
            Row4 prev;
            if (k)
                prev = out[k - 1].cost;
            out.push_back(row(cells, k, k ? &prev : nullptr, nullptr, nullptr));
        }
        return out;
    }

    std::vector<Row4> backward(const std::vector<int>& cells) {
        size_t n = cells.size();
        std::vector<Row4> back(n);
        for (int d = 0; d < 4; ++d) {
            back[n - 1][d].ok = true;
            back[n - 1][d].c = {0.0, 0.0};
        }
        for (size_t k = n - 1; k-- > 0;) {
            Bits hidden = bits_of(cells, k + 1);
            for (int d = 0; d < 4; ++d) {
                Row4 step = router.costs(fills[cells[k]].walks[d].back(), cells[k + 1], hidden);
                OptCost best;
                for (int dn = 0; dn < 4; ++dn) {
                    if (!step[dn].ok || !back[k + 1][dn].ok)
                        continue;
                    Cost total = step[dn].c + back[k + 1][dn].c;
                    if (!best.ok || total < best.c) {
                        best.ok = true;
                        best.c = total;
                    }
                }
                back[k][d] = best;
            }
        }
        return back;
    }

    static OptCost lowest(const Row4& costs) {
        OptCost out;
        for (const OptCost& c : costs)
            if (c.ok && (!out.ok || c.c < out.c))
                out = c;
        return out;
    }

    static OptCost floor_of(const Row4& costs) {
        OptCost out;
        for (const OptCost& c : costs) {
            if (!c.ok)
                continue;
            if (!out.ok) {
                out = c;
            } else {
                out.c.vis = std::min(out.c.vis, c.c.vis);
                out.c.len = std::min(out.c.len, c.c.len);
            }
        }
        return out;
    }

    // _gaps: no travel from the end of cell a walked d to the start of cell b
    // walked e is shorter than [d * 4 + e], whatever is filled.
    const std::array<double, 16>& gaps(int a, int b) {
        size_t n = router.ncells;
        if (router.gaps.empty()) {
            router.gaps.resize(n * n);
            router.have_gaps.assign(n * n, 0);
        }
        size_t key = (size_t)a * n + (size_t)b;
        std::array<double, 16>& found = router.gaps[key];
        if (router.have_gaps[key])
            return found;
        Bits everything(router.ncells);
        for (size_t c = 0; c < router.ncells; ++c)
            everything.set((int)c);
        // Each router says what holds for its travels (floors).
        for (int d = 0; d < 4; ++d) {
            std::array<double, 4> fl = router.floors(fills[a].walks[d].back(), b, everything);
            for (int e = 0; e < 4; ++e)
                found[d * 4 + e] = fl[e];
        }
        router.have_gaps[key] = 1;
        return found;
    }

    // _ahead: out[k - first][d] for k in first..last, a floor in both terms on
    // the cost from the end of cand[k] walked d to the end of the order.
    std::vector<Row4> ahead(const std::vector<int>& cand, const std::vector<Row4>& back, size_t first,
                            size_t last, int hi) {
        size_t n = cand.size();
        std::vector<Row4> out(last - first + 1);
        if ((size_t)(hi + 1) < n) {
            out[last - first] = back[hi + 1];
        } else {
            for (int d = 0; d < 4; ++d) {
                out[last - first][d].ok = true;
                out[last - first][d].c = {0.0, 0.0};
            }
        }
        for (size_t k = last; k-- > first;) {
            const std::array<double, 16>& g = gaps(cand[k], cand[k + 1]);
            const Row4& nxt = out[k + 1 - first];
            Row4& row = out[k - first];
            for (int d = 0; d < 4; ++d) {
                OptCost f;
                for (int e = 0; e < 4; ++e) {
                    if (!nxt[e].ok)
                        continue;
                    double vis = nxt[e].c.vis, len = g[d * 4 + e] + nxt[e].c.len;
                    if (!f.ok) {
                        f.ok = true;
                        f.c = {vis, len};
                    } else {
                        f.c.vis = std::min(f.c.vis, vis);
                        f.c.len = std::min(f.c.len, len);
                    }
                }
                row[d] = f;
            }
        }
        return out;
    }

    // _through: each walk's cost plus what lies ahead of it, least in both terms.
    static OptCost through(const Row4& costs, const Row4& ahead) {
        OptCost out;
        for (int d = 0; d < 4; ++d) {
            if (!costs[d].ok || !ahead[d].ok)
                continue;
            double vis = costs[d].c.vis + ahead[d].c.vis, len = costs[d].c.len + ahead[d].c.len;
            if (!out.ok) {
                out.ok = true;
                out.c = {vis, len};
            } else {
                out.c.vis = std::min(out.c.vis, vis);
                out.c.len = std::min(out.c.len, len);
            }
        }
        return out;
    }

    // _best_walks: min over (cost, walk), back through came_from.
    bool best_walks(const std::vector<TableRow>& table, Cost& best, std::vector<int>& walks) {
        int d = -1;
        for (int e = 0; e < 4; ++e) {
            const OptCost& c = table.back().cost[e];
            if (c.ok && (d < 0 || c.c < best)) {
                best = c.c;
                d = e;
            }
        }
        if (d < 0)
            return false;
        walks.assign(table.size(), 0);
        walks.back() = d;
        for (size_t k = table.size() - 1; k > 0; --k) {
            d = table[k].came_from[d];
            walks[k - 1] = d;
        }
        return true;
    }

    OptCost spliced_cost(const std::vector<int>& cells, const std::vector<int>& cand,
                         const std::vector<TableRow>& table, const std::vector<Row4>& back, size_t lo,
                         const OptCost& best) {
        int n = (int)cand.size();
        int hi = n - 1;
        while (hi >= (int)lo && cand[hi] == cells[hi])
            --hi;
        if (hi < (int)lo)
            return OptCost();
        int last = std::min(hi + 1, n - 1);
        if (hi + 1 < n) {
            bool any = false;
            for (int d = 0; d < 4; ++d)
                any = any || back[hi + 1][d].ok;
            if (!any)
                return OptCost();
        }
        size_t first = lo > 0 ? lo - 1 : 0;
        std::vector<Row4> ah;
        if (best.ok) {
            // Before any row: the row before lo, plus everything from there.
            ah = ahead(cand, back, first, (size_t)last, hi);
            OptCost bound;
            if (lo == 0) {
                Row4 head;
                for (int d = 0; d < 4; ++d) {
                    head[d].ok = true;
                    head[d].c = {0.0, start ? dist(*start, fills[cand[0]].walks[d].front()) : 0.0};
                }
                bound = through(head, ah[0]);
            } else {
                bound = through(table[lo - 1].cost, ah[lo - 1 - first]);
            }
            if (!bound.ok || !better(bound.c, best.c, tol))
                return OptCost();
        }
        Row4 prev;
        bool have_prev = lo > 0;
        if (have_prev)
            prev = table[lo - 1].cost;
        for (int k = (int)lo; k <= last; ++k) {
            const Cost* cb = nullptr;
            const Row4* cr = nullptr;
            if (best.ok && k >= 1) {
                cb = &best.c;
                cr = &ah[k - 1 - first];
            }
            TableRow r = row(cand, (size_t)k, have_prev ? &prev : nullptr, cb, cr);
            if (!floor_of(r.cost).ok)
                return OptCost();
            if (best.ok && k < last) {
                OptCost bound = through(r.cost, ah[k - first]);
                if (!bound.ok || !better(bound.c, best.c, tol))
                    return OptCost();
            }
            prev = r.cost;
            have_prev = true;
        }
        if (hi + 1 >= n)
            return lowest(prev);
        OptCost out;
        for (int d = 0; d < 4; ++d) {
            if (!prev[d].ok || !back[hi + 1][d].ok)
                continue;
            Cost e = prev[d].c + back[hi + 1][d].c;
            if (!out.ok || e < out.c) {
                out.ok = true;
                out.c = e;
            }
        }
        return out;
    }

    // _rearrangements, in its order, each move kept as its numbers and
    // written out by apply only when it is tried: a round on 83 cells has
    // some 41,000 moves, and building every order up front cost seconds.
    struct Move {
        int kind;  // 0: a run taken out and put back, 1: a swap, 2: a reversal
        int i, j, size;
        bool flip;
    };

    static std::vector<Move> rearrangements(size_t n) {
        std::vector<Move> out;
        for (int size = 1; size <= 3; ++size) {
            for (int i = 0; i + size <= (int)n; ++i) {
                for (int flip = 0; flip < (size > 1 ? 2 : 1); ++flip) {
                    for (int j = 0; j <= (int)n - size; ++j) {
                        if (j == i && !flip)
                            continue;
                        out.push_back({0, i, j, size, flip != 0});
                    }
                }
            }
        }
        for (int i = 0; i < (int)n; ++i)
            for (int j = i + 2; j < (int)n; ++j)
                out.push_back({1, i, j, 0, false});
        for (int i = 0; i < (int)n; ++i)
            for (int j = i + 4; j <= (int)n; ++j)
                out.push_back({2, i, j, 0, false});
        return out;
    }

    // The order a move makes of cells, into cand; returns its first changed
    // position.
    static size_t apply(const std::vector<int>& cells, const Move& m, std::vector<int>& cand) {
        cand.assign(cells.begin(), cells.end());
        if (m.kind == 1) {
            std::swap(cand[m.i], cand[m.j]);
            return (size_t)m.i;
        }
        if (m.kind == 2) {
            std::reverse(cand.begin() + m.i, cand.begin() + m.j);
            return (size_t)m.i;
        }
        // rest = cells without [i, i + size); cand = rest[:j] + run + rest[j:]
        size_t n = cells.size(), at = 0;
        auto rest = [&](size_t k) { return cells[k < (size_t)m.i ? k : k + m.size]; };
        for (size_t k = 0; k < (size_t)m.j; ++k)
            cand[at++] = rest(k);
        for (int r = 0; r < m.size; ++r)
            cand[at++] = cells[m.i + (m.flip ? m.size - 1 - r : r)];
        for (size_t k = m.j; k < n - m.size; ++k)
            cand[at++] = rest(k);
        return (size_t)std::min(m.i, m.j);
    }

    OptCost descend(std::vector<int>& cells, std::vector<int>& walks) {
        std::vector<TableRow> table = forward(cells);
        OptCost best;
        best.ok = best_walks(table, best.c, walks);
        std::vector<Row4> back = backward(cells);
        const std::vector<Move> moves = rearrangements(cells.size());
        std::vector<int> cand;
        size_t k = 0, quiet = 0;
        while (!moves.empty() && quiet < moves.size()) {
            size_t lo = apply(cells, moves[k % moves.size()], cand);
            OptCost cost = spliced_cost(cells, cand, table, back, lo, best);
            if (cost.ok && (!best.ok || better(cost.c, best.c, tol))) {
                cells = cand;
                table = forward(cells, &table, lo);
                best.ok = best_walks(table, best.c, walks);
                back = backward(cells);
                quiet = 0;
            } else {
                ++quiet;
            }
            ++k;
        }
        return best;
    }

    void improve(std::vector<int>& cells, std::vector<int>& walks, int kicks) {
        OptCost best = descend(cells, walks);
        if (cells.size() < 4)
            return;
        PyRandom rng(0);
        for (int t = 0; t < kicks; ++t) {
            std::vector<int> pqr = rng.sample3(1, (int)cells.size() - 1);
            std::sort(pqr.begin(), pqr.end());
            size_t p = pqr[0], q = pqr[1], r = pqr[2];
            std::vector<int> cand(cells.begin(), cells.begin() + p);
            cand.insert(cand.end(), cells.begin() + q, cells.begin() + r);
            cand.insert(cand.end(), cells.begin() + p, cells.begin() + q);
            cand.insert(cand.end(), cells.begin() + r, cells.end());
            std::vector<int> cand_walks;
            OptCost cost = descend(cand, cand_walks);
            if (cost.ok && (!best.ok || better(cost.c, best.c, tol))) {
                cells = cand;
                walks = cand_walks;
                best = cost;
            }
        }
    }

    // _greedy's order: from where the needle is, the cheapest next walk.
    std::vector<int> greedy(const std::vector<int>& todo, int first_cell) {
        std::vector<int> order;
        std::set<int> remaining(todo.begin(), todo.end());
        Pt pos = start ? *start : Pt{0.0, 0.0};
        if (first_cell >= 0) {
            order.push_back(first_cell);
            remaining.erase(first_cell);
            pos = fills[first_cell].walks[0].back();
        }
        while (!remaining.empty()) {
            Bits hidden(router.ncells);
            for (int c : remaining)
                hidden.set(c);
            std::vector<std::pair<int, int>> cands;
            std::vector<Pt> goals;
            for (int c : remaining)
                for (int d = 0; d < 4; ++d) {
                    cands.push_back({c, d});
                    goals.push_back(fills[c].walks[d].front());
                }
            std::vector<OptCost> cs;
            router.route(pos, goals, hidden, cs, nullptr);
            int pick = -1;
            for (size_t k = 0; k < cs.size(); ++k)
                if (cs[k].ok && (pick < 0 || cs[k].c < cs[pick].c))
                    pick = (int)k;
            if (pick < 0)
                throw Error{CP_ERR_PIECES};
            int c = cands[pick].first, d = cands[pick].second;
            order.push_back(c);
            remaining.erase(c);
            pos = fills[c].walks[d].back();
        }
        return order;
    }
};

struct PlanPiece {
    int kind;  // 0 fill, 1 travel
    std::vector<Pt> points;
    int cell, direction;
    double visible;
    std::vector<std::vector<Pt>> visible_parts;  // travel only
};

struct PlanOut {
    std::vector<std::pair<int, int>> order;
    std::vector<PlanPiece> pieces;
    std::vector<std::array<int, 4>> parts;  // plan_outside's: index, cell, first line, line count
};

// _one_piece: whether the cells in todo lie in one piece of the region,
// joined through portals or touching at a point. Checked before planning:
// the planner finds out only by searching, every travel to the other piece
// failing over to the corner search, which took minutes on two large pieces.
bool one_piece(const Decomposition& dec, const std::vector<int>& todo, double tol) {
    size_t n = dec.cells.size();
    std::vector<int> root(n);
    for (size_t c = 0; c < n; ++c)
        root[c] = (int)c;
    auto find = [&](int c) {
        while (root[c] != c) {
            root[c] = root[root[c]];
            c = root[c];
        }
        return c;
    };
    for (const Portal& p : dec.portals)
        root[find(p.cell_a)] = find(p.cell_b);
    struct Box {
        double x0, y0, x1, y1;
    };
    std::vector<Box> boxes;
    for (const Cell& cell : dec.cells) {
        Box b{cell.outline[0].x, cell.outline[0].y, cell.outline[0].x, cell.outline[0].y};
        for (const Pt& v : cell.outline) {
            b.x0 = std::min(b.x0, v.x); b.y0 = std::min(b.y0, v.y);
            b.x1 = std::max(b.x1, v.x); b.y1 = std::max(b.y1, v.y);
        }
        boxes.push_back({b.x0 - tol, b.y0 - tol, b.x1 + tol, b.y1 + tol});
    }
    auto touch = [&](size_t a, size_t b) {
        const size_t pair[2][2] = {{a, b}, {b, a}};
        for (const auto& uw : pair) {
            const std::vector<Pt>& ring = dec.cells[uw[1]].outline;
            for (const Pt& v : dec.cells[uw[0]].outline)
                for (size_t k = 0; k < ring.size(); ++k)
                    if (on_segment(v, ring[k], ring[(k + 1) % ring.size()], tol))
                        return true;
        }
        return false;
    };
    for (size_t a = 0; a < n; ++a)
        for (size_t b = a + 1; b < n; ++b) {
            if (find((int)a) == find((int)b))
                continue;
            const Box& ba = boxes[a];
            const Box& bb = boxes[b];
            if (ba.x0 > bb.x1 || bb.x0 > ba.x1 || ba.y0 > bb.y1 || bb.y0 > ba.y1)
                continue;
            if (touch(a, b))
                root[find((int)a)] = find((int)b);
        }
    for (int c : todo)
        if (find(c) != find(todo[0]))
            return false;
    return true;
}

PlanOut plan(const Decomposition& dec, const std::vector<Fill>& fills, const Pt* start, int kicks, double tol) {
    if (kicks < 0)
        throw Error{CP_ERR_KICKS};
    if (tol < 0.0)
        throw Error{CP_ERR_NEGATIVE_TOL};
    std::vector<int> todo;
    for (size_t c = 0; c < dec.cells.size(); ++c)
        if (!fills[c].lines.empty())
            todo.push_back((int)c);
    PlanOut out;
    if (todo.empty())
        return out;
    if (!one_piece(dec, todo, tol))
        throw Error{CP_ERR_PIECES};
    Router router(dec, fills, tol);
    Planner<Router> pl{router, fills, start, tol};
    std::vector<int> cells = pl.greedy(todo, start ? -1 : todo[0]);
    std::vector<int> walks;
    pl.improve(cells, walks, kicks);

    // _assemble
    bool have_pos = start != nullptr;
    Pt pos = start ? *start : Pt{0.0, 0.0};
    for (size_t i = 0; i < cells.size(); ++i) {
        int c = cells[i], d = walks[i];
        const std::vector<Pt>& walk = fills[c].walks[d];
        if (have_pos) {
            Bits hidden = pl.bits_of(cells, i);
            std::vector<OptCost> cs;
            std::vector<std::vector<Pt>> paths;
            std::vector<Pt> goal = {walk.front()};
            router.route(pos, goal, hidden, cs, &paths);
            if (!paths[0].empty()) {
                const std::vector<Pt>& path = paths[0];  // already shortcut by route
                if (!same(path.front(), path.back(), router.tol))
                    out.pieces.push_back({1, path, -1, -1, router.visible(path, hidden),
                                          router.visible_parts(path, hidden)});
            }
        }
        out.order.push_back({c, d});
        out.pieces.push_back({0, walk, c, d, 0.0, {}});
        pos = walk.back();
        have_pos = true;
    }
    return out;
}

}  // namespace
