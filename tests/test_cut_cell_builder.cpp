#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <set>

#include "cfd/core/measures.hpp"
#include "cfd/core/model.hpp"
#include "cfd/fv/cut_cell_builder.hpp"
#include "cfd/fv/mesh_checks.hpp"
#include "cfd/fv/stretched_axis.hpp"
#include "test_support.hpp"

using namespace cfd;
using namespace cfd::fv;

namespace {

/// @brief Totals gathered while checking a mesh.
struct MeshSummary {
    double fluid_area = 0.0;
    double wall_length = 0.0;
    Vec2 wall_an{0.0, 0.0};  ///< Σ A n over walls (zero for a closed solid).
    std::size_t internal = 0, outer = 0, walls = 0;
    std::size_t cells = 0;        ///< Cells created.
    std::size_t merged = 0;       ///< Fluid squares minus cells.
    double min_fraction = 2.0;    ///< Smallest area / square area.
};

/// @brief Check the invariants every built mesh must satisfy.
/// Merged cells cover several squares: every square maps to the cell that
/// covers it, and a cell's own grid index maps back to it.
MeshSummary check_mesh(const ModelPart& fluid, const CartesianGrid& g, const GridCellMap& map) {
    MeshSummary s;
    CHECK(fluid.IsTopologyFrozen());
    std::map<CellId, std::size_t> squares;
    std::size_t mapped = 0;
    for (std::size_t j = 0; j < g.Ny(); ++j)
        for (std::size_t i = 0; i < g.Nx(); ++i)
            if (const auto id = map.CellAt(i, j)) {
                ++mapped;
                ++squares[*id];
            }
    CHECK(squares.size() == fluid.CellIds().size());
    s.cells = fluid.CellIds().size();
    s.merged = mapped - s.cells;

    for (CellId id : fluid.CellIds()) {
        const Cell& c = fluid.GetCell(id);
        const auto [i, j] = c.GridIndex();
        const double square = g.SquareArea(i, j);
        const double h = g.XLine(i + 1) - g.XLine(i) + g.YLine(j + 1) - g.YLine(j);
        CHECK(map.CellAt(c.GridIndex()[0], c.GridIndex()[1]) == id);
        CHECK(norm(closure_vector(fluid, id)) <= 1e-12 * h);
        const double kappa = g.FluidFraction(c);
        double covered = 0.0;  // area of the squares of this cell
        for (std::size_t l = j > 0 ? j - 1 : 0; l < std::min(j + 2, g.Ny()); ++l)
            for (std::size_t k = i > 0 ? i - 1 : 0; k < std::min(i + 2, g.Nx()); ++k)
                if (map.CellAt(k, l) == id) covered += g.SquareArea(k, l);
        CHECK(kappa > 0.0 && c.Area() <= covered + 1e-12 * square);
        if (squares[id] > 1) CHECK(c.Kind() == CellKind::Cut);
        s.min_fraction = std::min(s.min_fraction, kappa);
        bool wall = false;
        for (FaceId fid : c.FaceIds()) wall = wall || fluid.GetFace(fid).Kind() == FaceKind::EmbeddedWall;
        CHECK((c.Kind() == CellKind::Cut) == wall);
        if (c.Kind() == CellKind::Regular) CHECK_NEAR(c.Area(), square, 1e-12 * square);
        s.fluid_area += c.Area();
    }
    for (FaceId fid : fluid.FaceIds()) {
        const Face& f = fluid.GetFace(fid);
        // Face nodes lie on the polygons of the cells they bound.
        const auto on_polygon = [&](CellId cid) {
            const auto& ids = fluid.GetCell(cid).NodeIds();
            return std::count(ids.begin(), ids.end(), f.NodeIds()[0]) == 1 &&
                   std::count(ids.begin(), ids.end(), f.NodeIds()[1]) == 1;
        };
        CHECK(on_polygon(f.Owner()));
        if (f.Kind() == FaceKind::Internal) {
            ++s.internal;
            CHECK(f.Neighbour() && *f.Neighbour() != f.Owner() && on_polygon(*f.Neighbour()));
            CHECK_THROWS(fluid.GetConditionForFace(fid));
        } else {
            CHECK(!f.Neighbour());
            const std::string& tag = fluid.GetConditionForFace(fid).Tag();
            if (f.Kind() == FaceKind::EmbeddedWall) {
                ++s.walls;
                CHECK(tag == "solid_wall");
                s.wall_length += f.Length();
                s.wall_an = add(s.wall_an, scale(f.Normal(), f.Length()));
            } else {
                ++s.outer;
                CHECK(tag == "left" || tag == "right" || tag == "bottom" || tag == "top");
            }
        }
    }
    CHECK(fluid.ConditionIds().size() == s.outer + s.walls);
    return s;
}

/// @brief Build a mesh into a fresh model and return its summary.
MeshSummary build_and_check(const CartesianGrid& g, const std::optional<Polygon>& solid, double merge = 0.0) {
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    const GridCellMap map = CutCellBuilder(g, merge).Build(fluid, solid);
    return check_mesh(fluid, g, map);
}

/// @brief Regular n-gon approximating a circle.
Polygon ngon(Vec2 c, double r, int n, double phase = 0.1) {
    Polygon p;
    for (int k = 0; k < n; ++k) {
        const double t = phase + 2.0 * std::numbers::pi * k / n;
        p.push_back({c[0] + r * std::cos(t), c[1] + r * std::sin(t)});
    }
    return p;
}

double perimeter(const Polygon& p) {
    double s = 0.0;
    for (std::size_t k = 0; k < p.size(); ++k) s += norm(sub(p[(k + 1) % p.size()], p[k]));
    return s;
}

void test_uncut() {
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    const CartesianGrid g{1, 1, 1.0, 1.0, {0.0, 0.0}};
    const GridCellMap map = CutCellBuilder(g).Build(fluid, std::nullopt);
    const Cell& c = fluid.GetCell(*map.CellAt(0, 0));
    CHECK_NEAR(c.Area(), 1.0, 1e-15);
    CHECK_NEAR(c.Centroid()[0], 0.5, 1e-15);
    CHECK_NEAR(c.Centroid()[1], 0.5, 1e-15);
    CHECK(c.Kind() == CellKind::Regular && c.FaceIds().size() == 4);
    for (FaceId fid : c.FaceIds()) {
        const Face& f = fluid.GetFace(fid);
        CHECK(f.Kind() == FaceKind::OuterBoundary);
        CHECK_NEAR(f.Length(), 1.0, 1e-15);
        CHECK_NEAR(dot(f.Normal(), sub(f.Centroid(), c.Centroid())), 0.5, 1e-15);  // outward
    }
    check_mesh(fluid, g, map);

    const CartesianGrid big{40, 20, 0.025, 0.025, {0.0, 0.0}};
    Model m2;
    ModelPart& f2 = m2.CreateModelPart("Fluid");
    const GridCellMap map2 = CutCellBuilder(big).Build(f2, std::nullopt);
    const MeshSummary s = check_mesh(f2, big, map2);
    CHECK(f2.CellIds().size() == 800 && f2.NodeIds().size() == 41 * 21);
    CHECK(s.internal == 39 * 20 + 40 * 19 && s.outer == 120 && s.walls == 0);
    CHECK_NEAR(s.fluid_area, 0.5, 1e-13);
}

void test_half_cut() {
    // Square (1, 1) is the unit square; the solid triangle cuts it along x + y = 1.
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    const CartesianGrid g{3, 3, 1.0, 1.0, {-1.0, -1.0}};
    const Polygon solid{{1.5, -0.5}, {1.5, 1.5}, {-0.5, 1.5}};
    const GridCellMap map = CutCellBuilder(g).Build(fluid, solid);
    const Cell& c = fluid.GetCell(*map.CellAt(1, 1));
    CHECK(c.Kind() == CellKind::Cut);
    CHECK_NEAR(c.Area(), 0.5, 1e-15);
    CHECK_NEAR(c.Centroid()[0], 1.0 / 3.0, 1e-15);
    CHECK_NEAR(c.Centroid()[1], 1.0 / 3.0, 1e-15);
    std::size_t open = 0, walls = 0;
    for (FaceId fid : c.FaceIds()) {
        const Face& f = fluid.GetFace(fid);
        if (f.Kind() == FaceKind::EmbeddedWall) {
            ++walls;
            CHECK(f.Owner() == c.Id());
            CHECK_NEAR(f.Length(), std::sqrt(2.0), 1e-15);
            CHECK_NEAR(f.Normal()[0], 1.0 / std::sqrt(2.0), 1e-15);
            CHECK_NEAR(f.Normal()[1], 1.0 / std::sqrt(2.0), 1e-15);
        } else {
            ++open;
            CHECK(f.Kind() == FaceKind::Internal);
            CHECK_NEAR(f.Length(), 1.0, 1e-15);
        }
    }
    CHECK(open == 2 && walls == 1);
    const MeshSummary s = check_mesh(fluid, g, map);
    CHECK_NEAR(s.fluid_area, 9.0 - 2.0, 1e-13);
    CHECK_NEAR(s.wall_length, perimeter(solid), 1e-13);
    CHECK_NEAR(norm(s.wall_an), 0.0, 1e-13);
}

void test_aligned_walls() {
    // Solid covers squares (1..2, 1..2) exactly.
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    const CartesianGrid g{4, 4, 1.0, 1.0, {0.0, 0.0}};
    const GridCellMap map = CutCellBuilder(g).Build(fluid, Polygon{{1, 1}, {3, 1}, {3, 3}, {1, 3}});
    for (std::size_t i : {1, 2})
        for (std::size_t j : {1, 2}) CHECK(!map.CellAt(i, j));
    const MeshSummary s = check_mesh(fluid, g, map);
    CHECK(fluid.CellIds().size() == 12);
    CHECK(s.walls == 8 && s.internal == 12 && s.outer == 16);  // no open face through the solid
    CHECK_NEAR(s.wall_length, 8.0, 1e-14);
    const Cell& left = fluid.GetCell(*map.CellAt(0, 1));
    CHECK(left.Kind() == CellKind::Cut);
    CHECK_NEAR(left.Area(), 1.0, 1e-15);
    CHECK(fluid.GetCell(*map.CellAt(0, 0)).Kind() == CellKind::Regular);  // touches at a corner only
    for (FaceId fid : left.FaceIds()) {
        const Face& f = fluid.GetFace(fid);
        if (f.Kind() == FaceKind::EmbeddedWall) {
            CHECK_NEAR(f.Normal()[0], 1.0, 1e-15);  // into the solid
            CHECK_NEAR(f.Centroid()[0], 1.0, 1e-15);
        }
    }
}

void test_partially_aligned_wall() {
    // Bottom edge of the solid lies on y = 1 and covers half of the edge
    // between squares (0, 0) and (0, 1): one internal and one wall interval.
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    const CartesianGrid g{3, 3, 1.0, 1.0, {0.0, 0.0}};
    const Polygon solid{{0.5, 1.0}, {1.5, 1.0}, {1.5, 1.5}, {0.5, 1.5}};
    const GridCellMap map = CutCellBuilder(g).Build(fluid, solid);
    const Cell& below = fluid.GetCell(*map.CellAt(0, 0));
    CHECK(below.Kind() == CellKind::Cut);
    CHECK_NEAR(below.Area(), 1.0, 1e-15);
    double open_top = 0.0, wall_top = 0.0;
    for (FaceId fid : below.FaceIds()) {
        const Face& f = fluid.GetFace(fid);
        if (std::fabs(f.Centroid()[1] - 1.0) > 1e-12) continue;
        if (f.Kind() == FaceKind::Internal) open_top += f.Length();
        if (f.Kind() == FaceKind::EmbeddedWall) {
            wall_top += f.Length();
            CHECK(f.Owner() == below.Id());
            CHECK_NEAR(f.Normal()[1], 1.0, 1e-15);
        }
    }
    CHECK_NEAR(open_top, 0.5, 1e-15);
    CHECK_NEAR(wall_top, 0.5, 1e-15);
    CHECK_NEAR(fluid.GetCell(*map.CellAt(0, 1)).Area(), 0.75, 1e-15);
    const MeshSummary s = check_mesh(fluid, g, map);
    CHECK_NEAR(s.wall_length, perimeter(solid), 1e-14);  // wall counted once
    CHECK_NEAR(s.fluid_area, 9.0 - 0.5, 1e-14);
}

void test_polygonal_cylinder() {
    const CartesianGrid g{20, 20, 0.05, 0.05, {0.0, 0.0}};
    for (double shift : {0.0, 0.3 * 0.05, 0.71 * 0.05}) {
        const Polygon circle = ngon({0.517 + shift, 0.493}, 0.23, 24);
        const MeshSummary s = build_and_check(g, circle);
        CHECK_NEAR(s.fluid_area, 1.0 - signed_area(circle), 1e-13);
        CHECK_NEAR(s.wall_length, perimeter(circle), 1e-13);
        CHECK_NEAR(norm(s.wall_an), 0.0, 1e-13);
    }
    // Clockwise input gives the same mesh.
    Polygon cw = ngon({0.517, 0.493}, 0.23, 24);
    std::reverse(cw.begin(), cw.end());
    CHECK_NEAR(build_and_check(g, cw).fluid_area, 1.0 - std::fabs(signed_area(cw)), 1e-13);
}

void test_vertices_on_grid_nodes() {
    const CartesianGrid g{4, 4, 1.0, 1.0, {0.0, 0.0}};
    const Polygon diamond{{2, 1}, {3, 2}, {2, 3}, {1, 2}};
    MeshSummary s = build_and_check(g, diamond);
    CHECK_NEAR(s.fluid_area, 14.0, 1e-13);
    CHECK_NEAR(s.wall_length, 4.0 * std::sqrt(2.0), 1e-13);
    // A perturbation far below the tolerance resolves to the same mesh.
    Polygon nudged = diamond;
    for (Vec2& v : nudged) v = add(v, {1e-13, 1e-13});
    s = build_and_check(g, nudged);
    CHECK_NEAR(s.fluid_area, 14.0, 1e-9);
    CHECK_NEAR(norm(s.wall_an), 0.0, 1e-12);
}

void test_rejections() {
    const CartesianGrid g{3, 3, 1.0, 1.0, {0.0, 0.0}};
    const auto build = [&](const Polygon& solid) {
        Model model;
        ModelPart& fluid = model.CreateModelPart("Fluid");
        try {
            CutCellBuilder(g).Build(fluid, solid);
        } catch (...) {
            CHECK(fluid.NodeIds().empty() && fluid.CellIds().empty() && !fluid.IsTopologyFrozen());
            throw;
        }
    };
    CHECK_THROWS_WITH("solid polygon: polygon edges 0 and 2 intersect",
                      build({{0.5, 0.5}, {2.5, 2.5}, {2.5, 0.5}, {0.5, 2.0}}));
    CHECK_THROWS_WITH("lies on the boundary of the domain",
                      build({{0.5, 0.5}, {3.0, 0.5}, {2.5, 2.5}, {0.0, 1.5}}));
    CHECK_THROWS_WITH("covers the whole domain", build({{-1.0, -1.0}, {5.0, -1.0}, {5.0, 5.0}, {-1.0, 5.0}}));
    CHECK_THROWS_WITH("square (1, 1): fluid region has a hole", build({{1.2, 1.2}, {1.8, 1.2}, {1.8, 1.8}, {1.2, 1.8}}));
    CHECK_THROWS_WITH("square (1, 1): fluid region is disconnected",
                      build({{0.5, 1.4}, {2.5, 1.4}, {2.5, 1.6}, {0.5, 1.6}}));
    CHECK_THROWS_WITH("separate open intervals", build({{1.4, 0.5}, {1.6, 0.5}, {1.6, 1.5}, {1.4, 1.5}}));
    // Apex exactly on the grid line x = 1 with the solid on one side only.
    CHECK_THROWS_WITH("touches itself", build({{1.0, 1.5}, {1.4, 1.3}, {1.4, 1.7}}));

    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    fluid.CreateNewNode(1, {0, 0});
    CHECK_THROWS_WITH("must be empty", CutCellBuilder(g).Build(fluid, std::nullopt));
    CHECK_THROWS_WITH("not a root", CutCellBuilder(g).Build(fluid.CreateSubModelPart("Sub"), std::nullopt));

    CHECK_THROWS(CartesianGrid(0, 3, 1.0, 1.0, {0, 0}));
    CHECK_THROWS(CartesianGrid(3, 3, -1.0, 1.0, {0, 0}));
    CHECK_THROWS(CartesianGrid(3, 3, 1.0, 1.0, {0, 1.0 / 0.0}));
    CHECK_THROWS_WITH("too small", CutCellBuilder(CartesianGrid(3, 3, 1e-3, 1e-3, {1e6, 0})));
    CHECK_THROWS_WITH("strictly increasing", CartesianGrid(3, 3, 1e-12, 1e-12, {1e6, 0}));

    Model m2;
    ModelPart& f2 = m2.CreateModelPart("Fluid");
    const GridCellMap map = CutCellBuilder(g).Build(f2, std::nullopt);
    CHECK_THROWS(map.CellAt(3, 0));
    CHECK(map.CellAt(2, 2) == 9u);  // ID = 1 + i + nx * j
}

}  // namespace

void test_solid_beyond_domain() {
    // A 10° ramp rising from the bottom wall at x = 0.503 and leaving through the
    // right side: the solid is clipped, the covered parts of the bottom and right
    // sides get no faces, and the wall faces follow the ramp.
    const CartesianGrid g{20, 10, 0.1, 0.1, {0.0, 0.0}};
    const double t = std::tan(10.0 * std::numbers::pi / 180.0);
    const double xc = 0.503;
    const Polygon ramp{{xc - 0.1 / t, -0.1}, {2.5, -0.1}, {2.5, (2.5 - xc) * t}};
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    const GridCellMap map = CutCellBuilder(g, 0.5).Build(fluid, ramp);
    const MeshSummary s = check_mesh(fluid, g, map);
    const double h = (2.0 - xc) * t;  // ramp height at the right side
    CHECK_NEAR(s.fluid_area, 2.0 - 0.5 * (2.0 - xc) * h, 1e-13);
    CHECK_NEAR(s.wall_length, (2.0 - xc) / std::cos(10.0 * std::numbers::pi / 180.0), 1e-13);
    double bottom = 0.0, right = 0.0;
    for (FaceId fid : fluid.FaceIds()) {
        const Face& f = fluid.GetFace(fid);
        if (f.Kind() != FaceKind::OuterBoundary) continue;
        const std::string& tag = fluid.GetConditionForFace(fid).Tag();
        if (tag == "bottom") bottom += f.Length();
        if (tag == "right") right += f.Length();
    }
    CHECK_NEAR(bottom, xc, 1e-13);
    CHECK_NEAR(right, 1.0 - h, 1e-13);
}

void test_cell_merging() {
    const CartesianGrid g{20, 20, 0.05, 0.05, {0.0, 0.0}};
    for (double shift : {0.0, 0.3 * 0.05, 0.71 * 0.05}) {
        const Polygon circle = ngon({0.517 + shift, 0.493}, 0.23, 24);
        const MeshSummary plain = build_and_check(g, circle);
        const MeshSummary merged = build_and_check(g, circle, 0.5);
        CHECK(plain.min_fraction < 0.5);
        CHECK(plain.merged == 0);
        // Every small cell found a partner, and nothing else changed.
        CHECK(merged.min_fraction >= 0.5);
        CHECK(merged.merged > 0);
        CHECK(merged.cells + merged.merged == plain.cells);
        CHECK(merged.internal + merged.merged == plain.internal);
        CHECK(merged.walls == plain.walls && merged.outer == plain.outer);
        CHECK_NEAR(merged.fluid_area, plain.fluid_area, 1e-13);
        CHECK_NEAR(merged.wall_length, plain.wall_length, 1e-13);
    }

    // A sliver of square (1, 1) joins square (1, 2), away from the wall.
    const CartesianGrid g3{3, 3, 1.0, 1.0, {0.0, 0.0}};
    const Polygon slab{{0.4, 0.4}, {2.6, 0.4}, {2.6, 1.9}, {0.4, 1.9}};
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    const GridCellMap map = CutCellBuilder(g3, 0.5).Build(fluid, slab);
    const MeshSummary s = check_mesh(fluid, g3, map);
    CHECK(map.CellAt(1, 1) == map.CellAt(1, 2));
    const Cell& top = fluid.GetCell(*map.CellAt(1, 2));
    CHECK_NEAR(top.Area(), 1.1, 1e-14);
    CHECK_NEAR(top.Centroid()[1], (1.0 * 2.5 + 0.1 * 1.95) / 1.1, 1e-14);
    CHECK(top.GridIndex() == (std::array<std::size_t, 2>{1, 2}));
    CHECK_NEAR(s.fluid_area, 9.0 - 2.2 * 1.5, 1e-13);

    // Threshold 0 is the plain build; invalid thresholds are rejected.
    CHECK(build_and_check(g, ngon({0.517, 0.493}, 0.23, 24), 0.0).merged == 0);
    CHECK_THROWS_WITH("merge threshold", CutCellBuilder(g, 1.0));
    CHECK_THROWS_WITH("merge threshold", CutCellBuilder(g, -0.1));
}

void test_stretched_axis() {
    // Fine at a wall point and in an interval; every promise of the class.
    const StretchedAxis axis{-1.0, 3.0, 0.004, 1.15, 0.2, {{-1.0, -1.0}, {0.5, 0.8}}};
    const std::vector<double> x = axis.Lines();
    CHECK(x.front() == -1.0 && x.back() == 3.0);
    double largest = 0.0;
    for (std::size_t i = 0; i + 1 < x.size(); ++i) {
        const double h = x[i + 1] - x[i];
        largest = std::max(largest, h);
        if (i == 0 || (x[i + 1] > 0.5 && x[i] < 0.8)) CHECK(h <= 0.004 * (1.0 + 1e-9));
        if (i > 0) CHECK(std::max(h / (x[i] - x[i - 1]), (x[i] - x[i - 1]) / h) <= 1.15 * (1.0 + 1e-9));
    }
    CHECK(largest > 0.15 && largest <= 0.2 * (1.0 + 1e-9));
    CHECK(x.size() < 180);  // 1001 with equal squares

    // Small squares at both walls: symmetric.
    const std::vector<double> y = StretchedAxis{0.0, 1.0, 0.01, 1.2, 1.0, {{0.0, 0.0}, {1.0, 1.0}}}.Lines();
    for (std::size_t j = 0; j < y.size(); ++j) CHECK_NEAR(y[j] + y[y.size() - 1 - j], 1.0, 1e-13);

    CHECK((StretchedAxis{0.0, 1.0, 0.1, 1.1, 0.1, {}}.Lines().size() == 11));  // uniform
    CHECK_THROWS_WITH("'to' must be", (StretchedAxis{1.0, 1.0, 0.1, 1.1, 0.1, {}}.Lines()));
    CHECK_THROWS_WITH("'size' must be", (StretchedAxis{0.0, 1.0, 0.0, 1.1, 0.1, {}}.Lines()));
    CHECK_THROWS_WITH("'growth' must be", (StretchedAxis{0.0, 1.0, 0.1, 1.0, 0.1, {{0.0, 0.0}}}.Lines()));
    CHECK_THROWS_WITH("'max_size' must be", (StretchedAxis{0.0, 1.0, 0.1, 1.1, 0.05, {{0.0, 0.0}}}.Lines()));
    CHECK_THROWS_WITH("'fine' interval", (StretchedAxis{0.0, 1.0, 0.1, 1.1, 0.2, {{0.5, 1.5}}}.Lines()));
    CHECK_THROWS_WITH("million", (StretchedAxis{0.0, 1.0, 1e-9, 1.1, 0.2, {}}.Lines()));
    CHECK_THROWS_WITH("strictly increasing", CartesianGrid({0.0, 1.0, 1.0}, {0.0, 1.0}));
    CHECK_THROWS_WITH("at least two", CartesianGrid({0.0}, {0.0, 1.0}));
}

void test_stretched_cylinder() {
    // Area and wall length are exact for any spacing, with and without merging.
    Polygon circle;
    for (int k = 0; k < 96; ++k) {
        const double t = (k + 0.37) * 2.0 * std::numbers::pi / 96;
        circle.push_back({0.503 + 0.1 * std::cos(t), 0.511 + 0.1 * std::sin(t)});
    }
    const double solid = 0.5 * 96 * 0.01 * std::sin(2.0 * std::numbers::pi / 96);
    const CartesianGrid g(StretchedAxis{0.0, 2.0, 0.01, 1.2, 0.1, {{0.38, 0.55}}}.Lines(),
                          StretchedAxis{0.0, 1.0, 0.004, 1.2, 0.1, {{0.0, 0.0}, {0.4, 0.62}, {1.0, 1.0}}}.Lines());
    for (const double merge : {0.0, 0.5}) {
        Model model;
        ModelPart& fluid = model.CreateModelPart("Fluid");
        const GridCellMap map = CutCellBuilder(g, merge).Build(fluid, circle);
        const MeshSummary s = check_mesh(fluid, g, map);
        CHECK_NEAR(s.fluid_area, 2.0 - solid, 1e-13);
        CHECK_NEAR(s.wall_length, 96 * 0.2 * std::sin(std::numbers::pi / 96), 1e-12);
        CHECK((s.merged > 0) == (merge > 0.0));
        if (merge > 0.0) CHECK(s.min_fraction >= merge);
    }
}

int main() {
    cfd_test::run("uncut", test_uncut);
    cfd_test::run("half cut", test_half_cut);
    cfd_test::run("aligned walls", test_aligned_walls);
    cfd_test::run("partially aligned wall", test_partially_aligned_wall);
    cfd_test::run("polygonal cylinder", test_polygonal_cylinder);
    cfd_test::run("vertices on grid nodes", test_vertices_on_grid_nodes);
    cfd_test::run("rejections", test_rejections);
    cfd_test::run("cell merging", test_cell_merging);
    cfd_test::run("solid beyond the domain", test_solid_beyond_domain);
    cfd_test::run("stretched axis", test_stretched_axis);
    cfd_test::run("stretched cylinder", test_stretched_cylinder);
    return cfd_test::summary("test_cut_cell_builder");
}
