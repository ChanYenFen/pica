// coverage_path/decompose.hpp
// Part of coverage_path.cpp, which includes the parts in order and is
// the only file that does: hence the anonymous namespace.
// The cut: coverage_path.decompose.

#pragma once

#include "common.hpp"

namespace {

// --- the cut -----------------------------------------------------------------

struct Edge {
    Pt a, b;
};

struct Cell {
    std::vector<Pt> outline;  // input frame
    std::vector<Row> rows;    // sweep frame
};

struct Portal {
    int cell_a, cell_b;
    Pt p0, p1;
    std::vector<Pt> path;  // the stretch of row it lies on (along.hpp); empty: straight p0 p1
};

struct Decomposition {
    std::vector<Cell> cells;
    std::vector<Portal> portals;
    double angle = 0.0;
    bool has_angle = true;  // false: no sweep direction (along.hpp), the Python's angle None
    std::vector<std::vector<Pt>> rings;
};

struct Trap {
    double xl_lo, xr_lo, xl_hi, xr_hi;
};

struct PortalRow {
    int a, b;
    double y, x0, x1;
};

double x_at(const Edge& e, double y) {
    return e.a.x + (y - e.a.y) * (e.b.x - e.a.x) / (e.b.y - e.a.y);
}

std::vector<double> slab_levels(const std::vector<Edge>& edges, double tol) {
    std::set<double> ys;
    for (const Edge& e : edges) {
        ys.insert(e.a.y);
        ys.insert(e.b.y);
    }
    std::vector<double> levels;
    for (double y : ys) {
        if (levels.empty() || y - levels.back() > tol)
            levels.push_back(y);
    }
    if (levels.size() < 2)
        throw Error{CP_ERR_NO_HEIGHT};
    return levels;
}

std::vector<Trap> slab_spans(const std::vector<Edge>& edges, double y_lo, double y_hi, double tol) {
    double y_mid = 0.5 * (y_lo + y_hi);
    std::vector<std::pair<double, int>> crossing;
    for (int i = 0; i < (int)edges.size(); ++i) {
        const Edge& e = edges[i];
        if ((e.a.y < y_mid) != (e.b.y < y_mid))
            crossing.push_back({x_at(e, y_mid), i});
    }
    // Python's sort is stable; ties keep edge order.
    std::stable_sort(crossing.begin(), crossing.end(),
                     [](const std::pair<double, int>& p, const std::pair<double, int>& q) {
                         return p.first < q.first;
                     });
    if (crossing.size() % 2)
        throw Error{CP_ERR_ODD_CROSSINGS};

    struct Pair {
        double xm0, xm1;
        int e0, e1;
    };
    std::vector<Pair> pairs;
    for (size_t i = 0; i < crossing.size(); i += 2) {
        double xm0 = crossing[i].first, xm1 = crossing[i + 1].first;
        int e0 = crossing[i].second, e1 = crossing[i + 1].second;
        if (!pairs.empty() && xm0 - pairs.back().xm1 <= tol) {
            pairs.back().xm1 = xm1;
            pairs.back().e1 = e1;
        } else {
            pairs.push_back({xm0, xm1, e0, e1});
        }
    }
    std::vector<Trap> spans;
    for (const Pair& p : pairs) {
        if (p.xm1 - p.xm0 <= tol)
            continue;
        spans.push_back({x_at(edges[p.e0], y_lo), x_at(edges[p.e1], y_lo),
                         x_at(edges[p.e0], y_hi), x_at(edges[p.e1], y_hi)});
    }
    return spans;
}

void link_slabs(const std::vector<std::vector<Trap>>& trapezoids, const std::vector<double>& levels,
                double tol, std::vector<std::vector<Row>>& cells_rows, std::vector<PortalRow>& portals) {
    std::vector<std::vector<int>> cell_of(trapezoids.size());
    for (size_t k = 0; k < trapezoids.size(); ++k)
        cell_of[k].assign(trapezoids[k].size(), -1);

    static const std::vector<Trap> none;
    for (size_t k = 0; k < trapezoids.size(); ++k) {
        const std::vector<Trap>& here = trapezoids[k];
        const std::vector<Trap>& below = k > 0 ? trapezoids[k - 1] : none;
        double y_lo = levels[k], y_hi = levels[k + 1];

        struct Overlap {
            int i;
            double x0, x1;
        };
        std::vector<std::vector<Overlap>> overlaps(here.size());
        std::vector<std::vector<int>> above(below.size());
        for (size_t i = 0; i < below.size(); ++i) {
            double bl = below[i].xl_hi, br = below[i].xr_hi;
            for (size_t j = 0; j < here.size(); ++j) {
                double hl = here[j].xl_lo, hr = here[j].xr_lo;
                double x0 = std::max(bl, hl), x1 = std::min(br, hr);
                if (x1 - x0 > tol) {
                    overlaps[j].push_back({(int)i, x0, x1});
                    above[i].push_back((int)j);
                }
            }
        }

        for (size_t j = 0; j < here.size(); ++j) {
            const Trap& t = here[j];
            bool one_to_one = overlaps[j].size() == 1 && above[overlaps[j][0].i].size() == 1;
            if (one_to_one) {
                int cell = cell_of[k - 1][overlaps[j][0].i];
                cell_of[k][j] = cell;
                std::vector<Row>& rows = cells_rows[cell];
                const Row& last = rows.back();
                if (std::fabs(last.xl - t.xl_lo) > tol || std::fabs(last.xr - t.xr_lo) > tol)
                    rows.push_back({y_lo, t.xl_lo, t.xr_lo});
                rows.push_back({y_hi, t.xl_hi, t.xr_hi});
            } else {
                cell_of[k][j] = (int)cells_rows.size();
                cells_rows.push_back({{y_lo, t.xl_lo, t.xr_lo}, {y_hi, t.xl_hi, t.xr_hi}});
                for (const Overlap& o : overlaps[j])
                    portals.push_back({cell_of[k - 1][o.i], cell_of[k][j], y_lo, o.x0, o.x1});
            }
        }
    }
}

std::vector<Pt> rows_to_outline(const std::vector<Row>& rows) {
    std::vector<Pt> pts;
    for (const Row& r : rows)
        pts.push_back({r.xr, r.y});
    for (auto it = rows.rbegin(); it != rows.rend(); ++it)
        pts.push_back({it->xl, it->y});
    std::vector<Pt> out;
    for (const Pt& p : pts) {
        if (out.empty() || out.back() != p)
            out.push_back(p);
    }
    if (out.size() > 1 && out.front() == out.back())
        out.pop_back();
    return out;
}

std::vector<Pt> strip_closing(const std::vector<Pt>& ring) {
    std::vector<Pt> pts = ring;
    if (pts.size() > 1 && pts.front() == pts.back())
        pts.pop_back();
    return pts;
}

// polygon_area: signed shoelace area, positive for counter-clockwise.
double polygon_area(const std::vector<Pt>& ring) {
    size_t n = ring.size();
    double s = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const Pt& a = ring[i];
        const Pt& b = ring[(i + 1) % n];
        s += a.x * b.y - b.x * a.y;
    }
    return 0.5 * s;
}

Decomposition decompose(const std::vector<std::vector<Pt>>& rings, double angle, double tol) {
    if (tol < 0.0)
        throw Error{CP_ERR_NEGATIVE_TOL};
    double c = cos_alone(-angle), s = sin_alone(-angle);
    std::vector<Edge> edges;
    Decomposition dec;
    for (const auto& ring : rings) {
        std::vector<Pt> clean = strip_closing(ring);
        if (clean.size() < 3)
            throw Error{CP_ERR_RING_TOO_SHORT};
        dec.rings.push_back(clean);
        std::vector<Pt> pts;
        for (const Pt& p : clean)
            pts.push_back(rotate(p, c, s));
        for (size_t i = 0; i < pts.size(); ++i)
            edges.push_back({pts[i], pts[(i + 1) % pts.size()]});
    }

    std::vector<double> levels = slab_levels(edges, tol);
    std::vector<std::vector<Trap>> trapezoids;
    for (size_t k = 0; k + 1 < levels.size(); ++k)
        trapezoids.push_back(slab_spans(edges, levels[k], levels[k + 1], tol));

    std::vector<std::vector<Row>> cells_rows;
    std::vector<PortalRow> portal_rows;
    link_slabs(trapezoids, levels, tol, cells_rows, portal_rows);

    double cb = cos_alone(angle), sb = sin_alone(angle);
    for (auto& rows : cells_rows) {
        Cell cell;
        for (const Pt& p : rows_to_outline(rows))
            cell.outline.push_back(rotate(p, cb, sb));
        cell.rows = rows;
        dec.cells.push_back(cell);
    }
    for (const PortalRow& p : portal_rows)
        dec.portals.push_back({p.a, p.b, rotate({p.x0, p.y}, cb, sb), rotate({p.x1, p.y}, cb, sb), {}});
    dec.angle = angle;
    return dec;
}

}  // namespace
