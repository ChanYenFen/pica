// coverage_path/fill.hpp
// Part of coverage_path.cpp, which includes the parts in order and is
// the only file that does: hence the anonymous namespace.
// The fill: coverage_path.fill_cells and the walks.

#pragma once

#include "decompose.hpp"

namespace {

// --- the fill ----------------------------------------------------------------

struct Line {
    double y, xl, xr;  // sweep frame
};

struct Fill {
    int cell;
    std::vector<Pt> walks[4];                // input frame
    std::vector<std::vector<Pt>> lines;      // input frame, polylines; fill_cells' have two points
};

// The cell's x-interval on scanline y; false where the cell does not reach.
bool interval_at(const std::vector<Row>& rows, double y, double& xl, double& xr) {
    bool found = false;
    for (size_t k = 0; k + 1 < rows.size(); ++k) {
        double y0 = rows[k].y, l0 = rows[k].xl, r0 = rows[k].xr;
        double y1 = rows[k + 1].y, l1 = rows[k + 1].xl, r1 = rows[k + 1].xr;
        if (y < y0 || y > y1)
            continue;
        double a, b;
        if (y1 == y0) {
            a = std::min(l0, l1);
            b = std::max(r0, r1);
        } else {
            double t = (y - y0) / (y1 - y0);
            a = l0 + t * (l1 - l0);
            b = r0 + t * (r1 - r0);
        }
        xl = found ? std::min(xl, a) : a;
        xr = found ? std::max(xr, b) : b;
        found = true;
    }
    return found;
}

// Points and lines of one cell's zig-zag, in the sweep frame. grid_only: no
// line through the middle of a cell that catches none.
void zigzag(const std::vector<Row>& rows, double spacing, double phase, double tol, bool start_left,
            bool drop_top, bool grid_only, std::vector<Pt>& pts, std::vector<Line>& lines) {
    pts.clear();
    lines.clear();
    double y_bot = rows.front().y, y_top = rows.back().y;
    // int(math.ceil(...)) and int(math.floor(...)) in the Python.
    long long k0 = (long long)std::ceil((y_bot - phase) / spacing - 1e-9);
    long long k1;
    if (drop_top)
        k1 = (long long)std::ceil((y_top - phase) / spacing - 1e-9) - 1;
    else
        k1 = (long long)std::floor((y_top - phase) / spacing + 1e-9);
    for (long long k = k0; k <= k1; ++k) {
        double y = phase + (double)k * spacing;
        y = std::min(std::max(y, y_bot), y_top);
        double xl, xr;
        if (interval_at(rows, y, xl, xr) && xr - xl > tol)
            lines.push_back({y, xl, xr});
    }
    if (lines.empty()) {
        if (grid_only)
            return;
        double y = 0.5 * (y_bot + y_top);
        double xl, xr;
        if (!interval_at(rows, y, xl, xr) || xr - xl <= tol)
            return;
        lines.push_back({y, xl, xr});
    }
    for (size_t n = 0; n < lines.size(); ++n) {
        const Line& ln = lines[n];
        bool left_to_right = ((n % 2) == 0) == start_left;
        if (n > 0) {
            double y_prev = lines[n - 1].y;
            Pt start = left_to_right ? Pt{ln.xl, ln.y} : Pt{ln.xr, ln.y};
            // The corners only, as the Python's: a row vertex on a straight
            // stretch of the side is left out.
            std::vector<Pt> chain;
            for (const Row& r : rows)
                if (y_prev < r.y && r.y < ln.y)
                    chain.push_back({left_to_right ? r.xl : r.xr, r.y});
            for (size_t i = 0; i < chain.size(); ++i) {
                const Pt& nxt = i + 1 < chain.size() ? chain[i + 1] : start;
                if (!on_segment(chain[i], pts.back(), nxt, tol))
                    add_corner(pts, chain[i], start, tol);
            }
        }
        if (left_to_right) {
            pts.push_back({ln.xl, ln.y});
            pts.push_back({ln.xr, ln.y});
        } else {
            pts.push_back({ln.xr, ln.y});
            pts.push_back({ln.xl, ln.y});
        }
    }
}

// (y, lo, hi) at each row height strictly between y_lo and y_hi, the
// narrower interval where the cell steps at that height, ascending in y.
std::vector<Row> narrowest(const std::vector<Row>& rows, double y_lo, double y_hi) {
    std::map<double, std::pair<double, double>> out;
    for (const Row& r : rows) {
        if (y_lo < r.y && r.y < y_hi) {
            auto it = out.find(r.y);
            if (it != out.end())
                it->second = {std::max(it->second.first, r.xl), std::min(it->second.second, r.xr)};
            else
                out[r.y] = {r.xl, r.xr};
        }
    }
    std::vector<Row> levels;
    for (const auto& kv : out)
        levels.push_back({kv.first, kv.second.first, kv.second.second});
    return levels;
}

std::vector<Pt> shortest_in_cell(const std::vector<Row>& rows, const Pt& a, const Pt& b, double tol) {
    std::vector<Row> levels = narrowest(rows, a.y, b.y);
    auto clear = [&](const Pt& p, const Pt& q) {
        for (const Row& l : levels) {
            if (p.y < l.y && l.y < q.y) {
                double x = p.x + (q.x - p.x) * (l.y - p.y) / (q.y - p.y);
                if (x < l.xl - tol || x > l.xr + tol)
                    return false;
            }
        }
        return true;
    };
    if (clear(a, b))
        return {a, b};
    std::vector<Pt> nodes;
    nodes.push_back(a);
    for (const Row& l : levels) {
        nodes.push_back({l.xl, l.y});
        nodes.push_back({l.xr, l.y});
    }
    nodes.push_back(b);
    const double inf = std::numeric_limits<double>::infinity();
    std::vector<double> d(nodes.size(), inf);
    std::vector<int> prev(nodes.size(), -1);
    d[0] = 0.0;
    for (size_t j = 1; j < nodes.size(); ++j) {
        for (size_t i = 0; i < j; ++i) {
            if (d[i] < inf && nodes[i].y < nodes[j].y && clear(nodes[i], nodes[j])) {
                double nd = d[i] + dist(nodes[i], nodes[j]);
                if (nd < d[j]) {
                    d[j] = nd;
                    prev[j] = (int)i;
                }
            }
        }
    }
    std::vector<Pt> path;
    for (int j = (int)nodes.size() - 1; j != -1; j = prev[j])
        path.push_back(nodes[j]);
    std::reverse(path.begin(), path.end());
    return path;
}

std::vector<Pt> one_way(const std::vector<Row>& rows, const std::vector<Line>& lines, bool start_left,
                        double tol) {
    std::vector<Pt> pts;
    for (size_t n = 0; n < lines.size(); ++n) {
        const Line& ln = lines[n];
        Pt a = start_left ? Pt{ln.xl, ln.y} : Pt{ln.xr, ln.y};
        Pt b = start_left ? Pt{ln.xr, ln.y} : Pt{ln.xl, ln.y};
        if (n > 0) {
            std::vector<Pt> join = shortest_in_cell(rows, pts.back(), a, tol);
            for (size_t i = 1; i + 1 < join.size(); ++i)
                add_corner(pts, join[i], a, tol);
        }
        pts.push_back(a);
        pts.push_back(b);
    }
    return pts;
}

// _seam_lines: ONE_WAY_SEAMS' extra line below (side 0) and above (side 1)
// each cell, through the middle of each portal band, owned by the cell that
// holds the middle.
struct Seams {
    bool has[2] = {false, false};
    Line line[2];
};

std::map<int, Seams> seam_lines(const Decomposition& dec, const std::vector<std::vector<Line>>& lines,
                                double tol) {
    std::map<int, Seams> out;
    for (const Portal& p : dec.portals) {
        int a = p.cell_a, b = p.cell_b;
        if (lines[a].empty() || lines[b].empty())
            continue;
        double y_lo = lines[a].back().y, y_hi = lines[b].front().y;
        double y_mid = 0.5 * (y_lo + y_hi);
        if (y_hi - y_lo <= tol)
            continue;
        double y_portal = dec.cells[b].rows[0].y;
        int owner = y_mid <= y_portal + tol ? a : b;
        int side = owner == a ? 1 : 0;
        Seams& pair = out[owner];
        if (pair.has[side])
            continue;
        double xl, xr;
        if (interval_at(dec.cells[owner].rows, y_mid, xl, xr) && xr - xl > tol) {
            pair.has[side] = true;
            pair.line[side] = {y_mid, xl, xr};
        }
    }
    return out;
}

std::vector<Fill> fill_cells(const Decomposition& dec, double spacing, double phase, int link,
                             double tol, bool grid_only = false) {
    if (!(spacing > 0.0))
        throw Error{CP_ERR_SPACING};
    if (link != ZIGZAG && link != ONE_WAY && link != ONE_WAY_SEAMS)
        throw Error{CP_ERR_LINK};
    if (grid_only && link == ONE_WAY_SEAMS)
        throw Error{CP_ERR_GRID_SEAMS};
    double cb = cos_alone(dec.angle), sb = sin_alone(dec.angle);
    std::set<int> has_above;
    for (const Portal& p : dec.portals)
        has_above.insert(p.cell_a);
    size_t n = dec.cells.size();
    std::vector<std::vector<Pt>> zig_pts(n), zig_mirrored(n);
    std::vector<std::vector<Line>> zig_lines(n);
    for (size_t i = 0; i < n; ++i) {
        bool drop_top = has_above.count((int)i) > 0;
        std::vector<Line> unused;
        zigzag(dec.cells[i].rows, spacing, phase, tol, true, drop_top, grid_only, zig_pts[i], zig_lines[i]);
        zigzag(dec.cells[i].rows, spacing, phase, tol, false, drop_top, grid_only, zig_mirrored[i], unused);
    }
    std::map<int, Seams> seams;
    if (link == ONE_WAY_SEAMS)
        seams = seam_lines(dec, zig_lines, tol);
    std::vector<Fill> fills;
    for (size_t i = 0; i < n; ++i) {
        const std::vector<Row>& rows = dec.cells[i].rows;
        std::vector<Pt> pts = zig_pts[i], mirrored = zig_mirrored[i];
        std::vector<Line> lines = zig_lines[i];
        if (link == ONE_WAY || link == ONE_WAY_SEAMS) {
            auto s = seams.find((int)i);
            if (!lines.empty() && s != seams.end()) {
                if (s->second.has[0])
                    lines.insert(lines.begin(), s->second.line[0]);
                if (s->second.has[1])
                    lines.push_back(s->second.line[1]);
            }
            pts = one_way(rows, lines, true, tol);
            mirrored = one_way(rows, lines, false, tol);
        }
        Fill f;
        f.cell = (int)i;
        for (const Pt& p : pts)
            f.walks[0].push_back(rotate(p, cb, sb));
        for (const Pt& p : mirrored)
            f.walks[2].push_back(rotate(p, cb, sb));
        f.walks[1].assign(f.walks[0].rbegin(), f.walks[0].rend());
        f.walks[3].assign(f.walks[2].rbegin(), f.walks[2].rend());
        for (const Line& ln : lines)
            f.lines.push_back(std::vector<Pt>{rotate({ln.xl, ln.y}, cb, sb), rotate({ln.xr, ln.y}, cb, sb)});
        fills.push_back(f);
    }
    return fills;
}

}  // namespace
