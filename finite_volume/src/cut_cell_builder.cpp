#include "cfd/fv/cut_cell_builder.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#include "cfd/core/measures.hpp"
#include "cfd/fv/boundary_tags.hpp"
#include "cfd/geometry/clipping.hpp"
#include "cfd/geometry/polygon_validation.hpp"

namespace cfd::fv {
namespace {

using NodeIndex = std::size_t;  ///< Index into NodeRegistry (node ID - 1).

/// @brief Format a number for error messages.
std::string num(double v) {
    std::ostringstream s;
    s.precision(10);
    s << v;
    return s.str();
}

/// @brief Throw std::invalid_argument for background square (i, j).
[[noreturn]] void fail_square(std::size_t i, std::size_t j, const std::string& reason) {
    throw std::invalid_argument("cut-cell mesh: background square (" + std::to_string(i) + ", " +
                                std::to_string(j) + "): " + reason);
}

/// @brief Collects mesh vertices: snaps coordinates within the tolerance onto
///        grid lines and merges points closer than the tolerance (per axis).
class NodeRegistry {
public:
    NodeRegistry(const CartesianGrid& grid, double tol) : grid_(grid), tol_(tol), bucket_(4.0 * tol) {}

    /// @brief Index of the node at `p`, creating it if no node is within tolerance.
    NodeIndex Insert(Vec2 p) {
        p[0] = Snap(p[0], grid_.Origin()[0], grid_.Dx(), grid_.Nx(), true);
        p[1] = Snap(p[1], grid_.Origin()[1], grid_.Dy(), grid_.Ny(), false);
        const long long kx = Key(p[0]), ky = Key(p[1]);
        for (long long ox = -1; ox <= 1; ++ox)
            for (long long oy = -1; oy <= 1; ++oy) {
                const auto it = buckets_.find({kx + ox, ky + oy});
                if (it == buckets_.end()) continue;
                for (NodeIndex k : it->second)
                    if (std::fabs(points_[k][0] - p[0]) <= tol_ && std::fabs(points_[k][1] - p[1]) <= tol_) return k;
            }
        points_.push_back(p);
        buckets_[{kx, ky}].push_back(points_.size() - 1);
        return points_.size() - 1;
    }

    const Vec2& Point(NodeIndex k) const { return points_[k]; }  ///< Coordinates of a node.
    std::size_t Size() const noexcept { return points_.size(); }   ///< Number of nodes.

private:
    /// @brief Replace `v` by the nearest grid-line coordinate if within tolerance.
    double Snap(double v, double origin, double h, std::size_t n, bool x) const {
        const double s = std::round((v - origin) / h);
        if (s < 0.0 || s > static_cast<double>(n)) return v;
        const auto k = static_cast<std::size_t>(s);
        const double line = x ? grid_.XLine(k) : grid_.YLine(k);
        return std::fabs(v - line) <= tol_ ? line : v;
    }
    long long Key(double v) const { return static_cast<long long>(std::floor(v / bucket_)); }

    const CartesianGrid& grid_;
    double tol_, bucket_;
    std::vector<Vec2> points_;
    std::map<std::pair<long long, long long>, std::vector<NodeIndex>> buckets_;
};

/// @brief Planned fluid cell of one background square.
struct CellPlan {
    std::size_t i, j;
    std::vector<NodeIndex> ring;  ///< Counterclockwise boundary.
    double clipped_area;          ///< Area from the polygon subtraction.
    bool has_wall = false;        ///< Owns an embedded-wall face (cell is Cut).
};

/// @brief Grid edge line segment: (0 = vertical line x_i spanning row j,
///        1 = horizontal line y_j spanning column i, i, j).
using SlotKey = std::tuple<int, std::size_t, std::size_t>;

/// @brief Directed polygon edge of a cell lying on a grid edge.
struct SideEdge {
    std::size_t plan;
    NodeIndex a, b;
};

/// @brief Polygon edges on one grid edge from the cells on either side.
///        `first` is the left/lower square, `second` the right/upper one.
struct Slot {
    std::vector<SideEdge> first, second;
    std::vector<NodeIndex> breakpoints;  ///< Sorted along the edge.
};

/// @brief Where a cell polygon edge lies: which grid edge and which side.
struct SideRef {
    SlotKey key;
    bool first;
};

/// @brief Planned face.
struct FacePlan {
    FaceKind kind;
    std::size_t owner;
    std::optional<std::size_t> neighbour;
    NodeIndex a, b;
    std::string_view tag;  ///< Empty for internal faces.
};

/// @brief Grid edge on which the polygon edge pa -> pb of square (i, j) lies, if any.
std::optional<SideRef> classify_edge(const CartesianGrid& g, std::size_t i, std::size_t j, const Vec2& pa,
                                     const Vec2& pb) {
    const double x0 = g.XLine(i), x1 = g.XLine(i + 1), y0 = g.YLine(j), y1 = g.YLine(j + 1);
    if (pa[0] == x0 && pb[0] == x0) return SideRef{{0, i, j}, false};
    if (pa[0] == x1 && pb[0] == x1) return SideRef{{0, i + 1, j}, true};
    if (pa[1] == y0 && pb[1] == y0) return SideRef{{1, i, j}, false};
    if (pa[1] == y1 && pb[1] == y1) return SideRef{{1, i, j + 1}, true};
    return std::nullopt;
}

/// @brief Euclidean distance from `p` to the segment ab.
double distance_to_segment(const Vec2& p, const Vec2& a, const Vec2& b) {
    const Vec2 d = sub(b, a);
    const double len2 = dot(d, d);
    const double t = len2 > 0.0 ? std::clamp(dot(sub(p, a), d) / len2, 0.0, 1.0) : 0.0;
    return norm(sub(p, add(a, scale(d, t))));
}

/// @brief True if some node appears twice in the ring.
bool has_repeated_node(const std::vector<NodeIndex>& ring) {
    std::set<NodeIndex> seen(ring.begin(), ring.end());
    return seen.size() != ring.size();
}

/// @brief Join the counterclockwise ring `small` onto `big` along their shared
/// chain of edges, which lies on the segment a-b.
///
/// In `big` the chain runs u -> ... -> v and in `small` v -> ... -> u, where
/// {u, v} = {a, b}. The result is big's path v -> ... -> u followed by small's
/// path strictly between u and v. Returns nothing if the rings do not share
/// such a chain.
std::optional<std::vector<NodeIndex>> splice_rings(const std::vector<NodeIndex>& big,
                                                   const std::vector<NodeIndex>& small, NodeIndex a, NodeIndex b,
                                                   const std::function<Vec2(NodeIndex)>& point, double tol) {
    const auto index_of = [](const std::vector<NodeIndex>& r, NodeIndex k) -> std::optional<std::size_t> {
        const auto it = std::find(r.begin(), r.end(), k);
        if (it == r.end()) return std::nullopt;
        return static_cast<std::size_t>(it - r.begin());
    };
    const auto on_chain = [&](NodeIndex k) {
        return k == a || k == b || distance_to_segment(point(k), point(a), point(b)) <= tol;
    };
    const auto ia = index_of(big, a);
    if (!ia || !index_of(big, b)) return std::nullopt;
    const bool from_a = on_chain(big[(*ia + 1) % big.size()]);
    const NodeIndex u = from_a ? a : b, v = from_a ? b : a;
    const auto bu = index_of(big, u), bv = index_of(big, v), su = index_of(small, u), sv = index_of(small, v);
    if (!bu || !bv || !su || !sv || !on_chain(small[(*sv + 1) % small.size()])) return std::nullopt;

    std::vector<NodeIndex> out;
    for (std::size_t k = *bv;; k = (k + 1) % big.size()) {
        out.push_back(big[k]);
        if (k == *bu) break;
    }
    for (std::size_t k = (*su + 1) % small.size(); k != *sv; k = (k + 1) % small.size()) out.push_back(small[k]);
    return out;
}

}  // namespace

CutCellBuilder::CutCellBuilder(const CartesianGrid& grid, double merge_threshold)
    : grid_(grid), tolerance_(0.0), merge_threshold_(merge_threshold) {
    if (!(merge_threshold >= 0.0 && merge_threshold < 1.0))
        throw std::invalid_argument("CutCellBuilder: merge threshold " + num(merge_threshold) +
                                    " is outside [0, 1)");
    const double h = std::min(grid.Dx(), grid.Dy());
    const double extent = std::max({std::fabs(grid.XLine(0)), std::fabs(grid.XLine(grid.Nx())),
                                    std::fabs(grid.YLine(0)), std::fabs(grid.YLine(grid.Ny()))});
    tolerance_ = std::max(1e-10 * h, 1e3 * std::numeric_limits<double>::epsilon() * extent);
    if (tolerance_ > 1e-6 * h)
        throw std::invalid_argument("CutCellBuilder: grid spacing " + num(h) +
                                    " is too small for coordinates of magnitude " + num(extent));
}

GridCellMap CutCellBuilder::Build(ModelPart& root, const std::optional<Polygon>& solid) const {
    if (!root.IsRoot())
        throw std::invalid_argument("CutCellBuilder: '" + root.FullName() + "' is not a root model part");
    if (root.IsTopologyFrozen() || !root.NodeIds().empty() || !root.CellIds().empty() || !root.FaceIds().empty() ||
        !root.ConditionIds().empty())
        throw std::invalid_argument("CutCellBuilder: root model part '" + root.Name() + "' must be empty and unfrozen");

    const std::size_t nx = grid_.Nx(), ny = grid_.Ny();
    const double tol = tolerance_;
    const double dx = grid_.Dx(), dy = grid_.Dy();

    // 1. Validate and normalize the solid.
    std::optional<Polygon> body;
    Vec2 lo{0.0, 0.0}, hi{0.0, 0.0};
    if (solid) {
        try {
            geometry::validate_simple_polygon(*solid);
        } catch (const std::invalid_argument& e) {
            throw std::invalid_argument(std::string("solid polygon: ") + e.what());
        }
        body = geometry::to_counterclockwise(*solid);
        lo = hi = body->front();
        const double xmin = grid_.XLine(0), xmax = grid_.XLine(nx), ymin = grid_.YLine(0), ymax = grid_.YLine(ny);
        for (std::size_t k = 0; k < solid->size(); ++k) {
            const Vec2& v = (*solid)[k];
            // The solid may extend beyond the domain (it is clipped), but a
            // vertex on the domain boundary would touch it at a single point.
            const bool inside_x = v[0] > xmin - tol && v[0] < xmax + tol;
            const bool inside_y = v[1] > ymin - tol && v[1] < ymax + tol;
            const bool on_boundary =
                (inside_y && (std::fabs(v[0] - xmin) <= tol || std::fabs(v[0] - xmax) <= tol)) ||
                (inside_x && (std::fabs(v[1] - ymin) <= tol || std::fabs(v[1] - ymax) <= tol));
            if (on_boundary)
                throw std::invalid_argument("solid polygon: vertex " + std::to_string(k) + " (" + num(v[0]) + ", " +
                                            num(v[1]) + ") lies on the boundary of the domain [" + num(xmin) + ", " +
                                            num(xmax) + "] x [" + num(ymin) + ", " + num(ymax) +
                                            "]; move it inside or outside");
        }
        for (const Vec2& v : *body) {
            lo = {std::min(lo[0], v[0]), std::min(lo[1], v[1])};
            hi = {std::max(hi[0], v[0]), std::max(hi[1], v[1])};
        }
    }

    // 2-3. Fluid region of every square, as a ring of merged nodes.
    GridCellMap map(nx, ny);
    NodeRegistry nodes(grid_, tol);
    std::vector<CellPlan> plans;
    const double noise_area = tol * (dx + dy);
    for (std::size_t j = 0; j < ny; ++j) {
        for (std::size_t i = 0; i < nx; ++i) {
            const double x0 = grid_.XLine(i), x1 = grid_.XLine(i + 1), y0 = grid_.YLine(j), y1 = grid_.YLine(j + 1);
            const Polygon box{{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}};
            Polygon outline;
            double area = 0.0;
            const bool overlaps = body && hi[0] > x0 && lo[0] < x1 && hi[1] > y0 && lo[1] < y1;
            if (!overlaps) {
                outline = box;
                area = signed_area(box);
            } else {
                std::vector<geometry::PolygonWithHoles> pieces;
                try {
                    pieces = geometry::subtract(box, *body);
                } catch (const std::exception& e) {
                    fail_square(i, j, e.what());
                }
                std::erase_if(pieces, [&](const geometry::PolygonWithHoles& p) {
                    double a = signed_area(p.outer);
                    for (const Polygon& h : p.holes) a += signed_area(h);
                    return a <= noise_area;
                });
                if (pieces.empty()) continue;  // fully solid square: no cell
                if (pieces.size() > 1)
                    fail_square(i, j, "fluid region is disconnected (" + std::to_string(pieces.size()) +
                                          " pieces); unsupported in this release");
                if (!pieces[0].holes.empty()) {
                    // A hole touching the outer ring is how a pinch (solid touching
                    // the square's side at one point) is reported.
                    const Polygon& outer = pieces[0].outer;
                    for (const Polygon& hole : pieces[0].holes)
                        for (const Vec2& hv : hole)
                            for (std::size_t k = 0; k < outer.size(); ++k)
                                if (distance_to_segment(hv, outer[k], outer[(k + 1) % outer.size()]) <= tol)
                                    fail_square(i, j, "fluid boundary touches itself (pinch point at (" +
                                                          num(hv[0]) + ", " + num(hv[1]) +
                                                          ")); unsupported in this release");
                    fail_square(i, j, "fluid region has a hole (the solid lies inside the square without "
                                      "reaching its sides); refine the grid");
                }
                outline = pieces[0].outer;
                area = signed_area(outline);
            }
            CellPlan plan{i, j, {}, area};
            for (const Vec2& p : outline) {
                const NodeIndex k = nodes.Insert(p);
                if (plan.ring.empty() || plan.ring.back() != k) plan.ring.push_back(k);
            }
            while (plan.ring.size() > 1 && plan.ring.front() == plan.ring.back()) plan.ring.pop_back();
            if (plan.ring.size() < 3)
                fail_square(i, j, "fluid area " + num(area) + " collapses at merge tolerance " + num(tol) +
                                      "; the geometry cannot be resolved reliably");
            if (has_repeated_node(plan.ring))
                fail_square(i, j, "fluid boundary touches itself (pinch point); unsupported in this release");
            plans.push_back(std::move(plan));
        }
    }

    if (plans.empty()) throw std::invalid_argument("solid polygon: covers the whole domain; no fluid cell is left");

    // 4-5. Sort polygon edges into grid-edge slots or interior wall faces.
    std::map<SlotKey, Slot> slots;
    std::vector<FacePlan> faces;
    for (std::size_t p = 0; p < plans.size(); ++p) {
        CellPlan& c = plans[p];
        const std::size_t n = c.ring.size();
        for (std::size_t k = 0; k < n; ++k) {
            const NodeIndex a = c.ring[k], b = c.ring[(k + 1) % n];
            if (const auto side = classify_edge(grid_, c.i, c.j, nodes.Point(a), nodes.Point(b))) {
                Slot& s = slots[side->key];
                (side->first ? s.first : s.second).push_back({p, a, b});
            } else {
                // Interior edge of a counterclockwise ring: its right-hand normal
                // already points out of the fluid, into the solid.
                faces.push_back({FaceKind::EmbeddedWall, p, std::nullopt, a, b, tags::kSolidWall});
                c.has_wall = true;
            }
        }
    }

    // Split each grid edge into intervals using the vertices of both sides.
    for (auto& [key, slot] : slots) {
        const auto [orientation, li, lj] = key;
        const bool vertical = orientation == 0;
        const int axis = vertical ? 1 : 0;
        const auto param = [&](NodeIndex k) { return nodes.Point(k)[axis]; };
        std::string_view outer_tag;
        if (vertical && li == 0) outer_tag = tags::kLeft;
        else if (vertical && li == nx) outer_tag = tags::kRight;
        else if (!vertical && lj == 0) outer_tag = tags::kBottom;
        else if (!vertical && lj == ny) outer_tag = tags::kTop;

        auto& bp = slot.breakpoints;
        for (const auto* list : {&slot.first, &slot.second})
            for (const SideEdge& e : *list) {
                bp.push_back(e.a);
                bp.push_back(e.b);
            }
        std::sort(bp.begin(), bp.end(), [&](NodeIndex u, NodeIndex v) {
            return std::make_pair(param(u), u) < std::make_pair(param(v), v);
        });
        bp.erase(std::unique(bp.begin(), bp.end()), bp.end());

        const auto covered = [&](const std::vector<SideEdge>& edges, double s0, double s1) {
            for (const SideEdge& e : edges) {
                const double pa = param(e.a), pb = param(e.b);
                if (std::min(pa, pb) <= s0 && std::max(pa, pb) >= s1) return true;
            }
            return false;
        };

        std::vector<FacePlan> runs;
        for (std::size_t k = 0; k + 1 < bp.size(); ++k) {
            const bool f = covered(slot.first, param(bp[k]), param(bp[k + 1]));
            const bool s = covered(slot.second, param(bp[k]), param(bp[k + 1]));
            if (!f && !s) continue;
            FacePlan r{};
            if (f && s) {
                r = {FaceKind::Internal, slot.first.front().plan, slot.second.front().plan, bp[k], bp[k + 1], {}};
            } else {
                const std::size_t owner = f ? slot.first.front().plan : slot.second.front().plan;
                r = outer_tag.empty()
                        ? FacePlan{FaceKind::EmbeddedWall, owner, std::nullopt, bp[k], bp[k + 1], tags::kSolidWall}
                        : FacePlan{FaceKind::OuterBoundary, owner, std::nullopt, bp[k], bp[k + 1], outer_tag};
            }
            FacePlan* last = runs.empty() ? nullptr : &runs.back();
            if (last && last->b == r.a && last->kind == r.kind && last->owner == r.owner &&
                last->neighbour == r.neighbour)
                last->b = r.b;
            else
                runs.push_back(r);
        }

        const auto open = std::count_if(runs.begin(), runs.end(),
                                        [](const FacePlan& r) { return r.kind == FaceKind::Internal; });
        if (open > 1) {
            const CellPlan& c = plans[slot.first.front().plan];
            fail_square(c.i, c.j, "the grid edge shared with square (" +
                                      std::to_string(plans[slot.second.front().plan].i) + ", " +
                                      std::to_string(plans[slot.second.front().plan].j) + ") has " +
                                      std::to_string(open) + " separate open intervals; unsupported in this release");
        }

        for (FacePlan& r : runs) {
            // Orient the normal out of the owner's (convex) background square.
            const CellPlan& c = plans[r.owner];
            const Vec2 centre{0.5 * (grid_.XLine(c.i) + grid_.XLine(c.i + 1)),
                              0.5 * (grid_.YLine(c.j) + grid_.YLine(c.j + 1))};
            const SegmentMeasures m = segment_measures(nodes.Point(r.a), nodes.Point(r.b));
            if (dot(m.normal, sub(m.centroid, centre)) < 0.0) std::swap(r.a, r.b);
            if (r.kind == FaceKind::EmbeddedWall) plans[r.owner].has_wall = true;
            faces.push_back(r);
        }
    }

    // Insert interval end points into the cell rings (collinear vertices).
    for (CellPlan& c : plans) {
        std::vector<NodeIndex> ring;
        const std::size_t n = c.ring.size();
        for (std::size_t k = 0; k < n; ++k) {
            const NodeIndex a = c.ring[k], b = c.ring[(k + 1) % n];
            ring.push_back(a);
            const auto side = classify_edge(grid_, c.i, c.j, nodes.Point(a), nodes.Point(b));
            if (!side) continue;
            const int axis = std::get<0>(side->key) == 0 ? 1 : 0;
            const double pa = nodes.Point(a)[axis], pb = nodes.Point(b)[axis];
            const auto& bp = slots.at(side->key).breakpoints;
            if (pa < pb) {
                for (NodeIndex q : bp)
                    if (nodes.Point(q)[axis] > pa && nodes.Point(q)[axis] < pb) ring.push_back(q);
            } else {
                for (auto it = bp.rbegin(); it != bp.rend(); ++it)
                    if (nodes.Point(*it)[axis] < pa && nodes.Point(*it)[axis] > pb) ring.push_back(*it);
            }
        }
        if (has_repeated_node(ring))
            fail_square(c.i, c.j, "fluid boundary touches itself (pinch point); unsupported in this release");
        c.ring = std::move(ring);
    }

    // 6. Validate closure and area before touching the model part.
    std::vector<Vec2> closure(plans.size(), Vec2{0.0, 0.0});
    for (const FacePlan& f : faces) {
        const SegmentMeasures m = segment_measures(nodes.Point(f.a), nodes.Point(f.b));
        const Vec2 an = scale(m.normal, m.length);
        closure[f.owner] = add(closure[f.owner], an);
        if (f.neighbour) closure[*f.neighbour] = sub(closure[*f.neighbour], an);
    }
    for (std::size_t p = 0; p < plans.size(); ++p) {
        const CellPlan& c = plans[p];
        if (norm(closure[p]) > 1e-12 * (dx + dy))
            fail_square(c.i, c.j, "geometric closure violated: |sum A n| = " + num(norm(closure[p])));
        Polygon pts;
        for (NodeIndex k : c.ring) pts.push_back(nodes.Point(k));
        const double area = signed_area(pts);
        if (std::fabs(area - c.clipped_area) > 1e-8 * dx * dy)
            fail_square(c.i, c.j, "fluid area changes from " + num(c.clipped_area) + " to " + num(area) +
                                      " when vertices are merged at tolerance " + num(tol) +
                                      "; the geometry cannot be resolved reliably");
    }

    // 7. Merge small cut cells into a neighbour (optional).
    std::vector<std::size_t> rep(plans.size());
    std::iota(rep.begin(), rep.end(), std::size_t{0});
    if (merge_threshold_ > 0.0) {
        const double square = grid_.SquareArea();
        const auto small = [&](std::size_t p) { return plans[p].clipped_area < merge_threshold_ * square; };
        std::vector<Vec2> wall(plans.size(), Vec2{0.0, 0.0});  // sum of A n over walls, into the solid
        std::vector<std::vector<std::size_t>> internal(plans.size());
        for (std::size_t k = 0; k < faces.size(); ++k) {
            const FacePlan& f = faces[k];
            const SegmentMeasures m = segment_measures(nodes.Point(f.a), nodes.Point(f.b));
            if (f.kind == FaceKind::EmbeddedWall) wall[f.owner] = add(wall[f.owner], scale(m.normal, m.length));
            if (f.kind == FaceKind::Internal) {
                internal[f.owner].push_back(k);
                internal[*f.neighbour].push_back(k);
            }
        }
        const auto point = [&](NodeIndex k) { return nodes.Point(k); };
        for (std::size_t p = 0; p < plans.size(); ++p) {
            if (!small(p)) continue;
            // Prefer the face pointing away from the wall, then the longest.
            const double wn = norm(wall[p]);
            const Vec2 away = wn > 0.0 ? scale(wall[p], -1.0 / wn) : Vec2{0.0, 0.0};
            std::optional<std::size_t> best;
            double best_score = -1.0;
            for (std::size_t k : internal[p]) {
                const FacePlan& f = faces[k];
                const std::size_t q = f.owner == p ? *f.neighbour : f.owner;
                if (small(q)) continue;
                const SegmentMeasures m = segment_measures(nodes.Point(f.a), nodes.Point(f.b));
                const double outward = f.owner == p ? 1.0 : -1.0;
                const double score = m.length * (1.0 + outward * dot(m.normal, away));
                if (score > best_score) {
                    best_score = score;
                    best = k;
                }
            }
            if (!best) continue;
            const FacePlan& f = faces[*best];
            const std::size_t q = f.owner == p ? *f.neighbour : f.owner;
            auto joined = splice_rings(plans[q].ring, plans[p].ring, f.a, f.b, point, tol);
            if (!joined || has_repeated_node(*joined)) continue;
            plans[q].ring = std::move(*joined);
            plans[q].has_wall = plans[q].has_wall || plans[p].has_wall;
            rep[p] = q;
        }
        std::erase_if(faces, [&](const FacePlan& f) {
            return f.kind == FaceKind::Internal && rep[f.owner] == rep[*f.neighbour];
        });
        for (FacePlan& f : faces) {
            f.owner = rep[f.owner];
            if (f.neighbour) f.neighbour = rep[*f.neighbour];
        }
    }

    // Create the entities.
    std::vector<bool> used(nodes.Size(), false);
    for (std::size_t p = 0; p < plans.size(); ++p)
        if (rep[p] == p)
            for (NodeIndex k : plans[p].ring) used[k] = true;
    for (const FacePlan& f : faces) used[f.a] = used[f.b] = true;
    for (NodeIndex k = 0; k < nodes.Size(); ++k)
        if (used[k]) root.CreateNewNode(k + 1, nodes.Point(k));

    std::vector<CellId> cell_ids(plans.size());
    for (std::size_t p = 0; p < plans.size(); ++p) {
        const CellPlan& c = plans[p];
        if (rep[p] != p) continue;
        std::vector<NodeId> polygon;
        polygon.reserve(c.ring.size());
        for (NodeIndex k : c.ring) polygon.push_back(k + 1);
        cell_ids[p] = 1 + c.i + nx * c.j;
        root.CreateNewCell(cell_ids[p], {c.i, c.j}, c.has_wall ? CellKind::Cut : CellKind::Regular, polygon);
    }
    for (std::size_t p = 0; p < plans.size(); ++p) {
        cell_ids[p] = cell_ids[rep[p]];
        map.cells_[plans[p].i + nx * plans[p].j] = cell_ids[p];
    }

    ConditionId next_condition = 1;
    for (std::size_t k = 0; k < faces.size(); ++k) {
        const FacePlan& f = faces[k];
        const FaceId fid = k + 1;
        const std::optional<CellId> nb = f.neighbour ? std::optional<CellId>(cell_ids[*f.neighbour]) : std::nullopt;
        root.CreateNewFace(fid, cell_ids[f.owner], nb, f.kind, {f.a + 1, f.b + 1});
        if (f.kind != FaceKind::Internal) root.CreateNewCondition(next_condition++, fid, std::string(f.tag));
    }
    root.FreezeTopology();
    return map;
}

}  // namespace cfd::fv
