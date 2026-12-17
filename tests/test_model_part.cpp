#include <algorithm>
#include <set>

#include "cfd/core/model.hpp"
#include "test_meshes.hpp"
#include "test_support.hpp"

using namespace cfd;

namespace {

bool contains(const std::vector<EntityId>& ids, EntityId id) {
    return std::find(ids.begin(), ids.end(), id) != ids.end();
}

void test_construction_and_measures() {
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    cfd_test::build_two_cell_mesh(fluid);

    CHECK(fluid.NodeIds().size() == 6);
    CHECK(fluid.CellIds().size() == 2);
    CHECK(fluid.FaceIds().size() == 7);
    CHECK(fluid.ConditionIds().size() == 6);
    CHECK(fluid.IsTopologyFrozen());

    const Cell& c = fluid.GetCell(205);
    CHECK_NEAR(c.Area(), 1.0, 1e-15);
    CHECK_NEAR(c.Centroid()[0], 1.5, 1e-15);
    CHECK(c.GridIndex()[0] == 1);

    const Face& f = fluid.GetFace(7);
    CHECK_NEAR(f.Length(), 1.0, 1e-15);
    CHECK_NEAR(f.Normal()[0], 1.0, 1e-15);
    CHECK_NEAR(f.Normal()[1], 0.0, 1e-15);
    CHECK_NEAR(f.Centroid()[1], 0.5, 1e-15);

    // Creating a face attaches it to both incident cells.
    CHECK(contains(fluid.GetCell(101).FaceIds(), 7));
    CHECK(contains(fluid.GetCell(205).FaceIds(), 7));
    CHECK(fluid.GetCell(101).FaceIds().size() == 4);

    // Internal faces: two distinct cells, no condition. Boundary faces: exactly one.
    std::set<FaceId> conditioned;
    for (ConditionId id : fluid.ConditionIds()) CHECK(conditioned.insert(fluid.GetCondition(id).GetFaceId()).second);
    for (FaceId id : fluid.FaceIds()) {
        const Face& face = fluid.GetFace(id);
        if (face.Kind() == FaceKind::Internal) {
            CHECK(face.Neighbour().has_value() && *face.Neighbour() != face.Owner());
            CHECK(!conditioned.count(id));
            CHECK_THROWS_WITH("no condition", fluid.GetConditionForFace(id));
        } else {
            CHECK(!face.Neighbour().has_value());
            CHECK(conditioned.count(id) == 1);
            CHECK(fluid.GetConditionForFace(id).GetFaceId() == id);
        }
    }
    CHECK(fluid.GetConditionForFace(19).Tag() == "right");

    // Owner-outward normals of each regular cell close: sum of length * n = 0.
    for (CellId cid : fluid.CellIds()) {
        Vec2 sum{0, 0};
        for (FaceId fid : fluid.GetCell(cid).FaceIds()) {
            const Face& face = fluid.GetFace(fid);
            const double sign = face.Owner() == cid ? 1.0 : -1.0;
            sum = add(sum, scale(face.Normal(), sign * face.Length()));
        }
        CHECK_NEAR(norm(sum), 0.0, 1e-14);
    }
}

void test_submodel_parts() {
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    cfd_test::build_two_cell_mesh(fluid);

    ModelPart& left_cells = fluid.CreateSubModelPart("LeftCells");
    ModelPart& walls = fluid.CreateSubModelPart("Walls");
    ModelPart& bottom = walls.CreateSubModelPart("Bottom");
    CHECK(&model.GetModelPart("Fluid.Walls.Bottom") == &bottom);
    CHECK(bottom.FullName() == "Fluid.Walls.Bottom");
    CHECK(&bottom.GetRootModelPart() == &fluid);
    CHECK(model.HasModelPart("Fluid.Walls") && !model.HasModelPart("Fluid.Nope"));

    // Cell closure: faces and nodes come with the cell.
    left_cells.AddCell(101);
    CHECK(left_cells.CellIds().size() == 1);
    CHECK(left_cells.FaceIds().size() == 4);
    CHECK(left_cells.NodeIds().size() == 4);
    CHECK(left_cells.HasFace(7) && left_cells.HasNode(20));
    CHECK(!left_cells.HasCondition(1003));  // a cell does not pull in conditions

    // Condition closure: face and nodes, never adjacent cells. Propagates to ancestors.
    for (ConditionId id : fluid.ConditionIds())
        if (fluid.GetCondition(id).Tag() == "bottom") bottom.AddCondition(id);
    CHECK(bottom.ConditionIds().size() == 2);
    CHECK(bottom.FaceIds().size() == 2);
    CHECK(bottom.NodeIds().size() == 3);  // 10, 20, 50
    CHECK(bottom.CellIds().empty());
    CHECK(walls.ConditionIds().size() == 2 && walls.HasNode(50));
    CHECK(fluid.NodeIds().size() == 6);  // root unchanged

    // Overlapping parts share root-owned objects.
    CHECK(&left_cells.GetNode(20) == &bottom.GetNode(20));
    CHECK(&left_cells.GetNode(20) == &fluid.GetNode(20));
    CHECK(&left_cells.GetFace(3) == &bottom.GetFace(3));

    // Idempotent adds.
    left_cells.AddCell(101);
    bottom.AddCondition(1003);
    CHECK(left_cells.CellIds().size() == 1 && bottom.ConditionIds().size() == 2);

    // Getters on a subpart check membership.
    CHECK_THROWS_WITH("not in model part 'Fluid.Walls.Bottom'", bottom.GetCell(101));
    CHECK_THROWS(left_cells.GetNode(50));

    // Face closure.
    ModelPart& f_only = fluid.CreateSubModelPart("FaceOnly");
    f_only.AddFace(7);
    CHECK(f_only.NodeIds().size() == 2 && f_only.CellIds().empty());

    // Name and path errors.
    CHECK_THROWS_WITH("already exists", fluid.CreateSubModelPart("Walls"));
    CHECK_THROWS(fluid.CreateSubModelPart("a.b"));
    CHECK_THROWS(fluid.CreateSubModelPart(""));
    CHECK_THROWS(model.CreateModelPart("Fluid"));
    CHECK_THROWS(model.GetModelPart("Fluid.Walls.Nope"));
    CHECK_THROWS(model.GetModelPart("Nope"));
}

void test_rejections() {
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    ModelPart& early = fluid.CreateSubModelPart("Early");
    cfd_test::build_two_cell_mesh(fluid, /*freeze=*/false);

    // Duplicate and invalid IDs.
    CHECK_THROWS_WITH("duplicate node id 10", fluid.CreateNewNode(10, {5, 5}));
    CHECK_THROWS_WITH("positive", fluid.CreateNewNode(0, {5, 5}));
    CHECK_THROWS(fluid.CreateNewCell(101, {0, 0}, CellKind::Regular, {10, 20, 30}));

    // Unknown references leave storage untouched.
    const std::size_t n_cells = fluid.CellIds().size();
    CHECK_THROWS_WITH("unknown node id 999", fluid.CreateNewCell(300, {2, 0}, CellKind::Regular, {10, 20, 999}));
    CHECK(fluid.CellIds().size() == n_cells);
    CHECK_THROWS_WITH("unknown cell id 999", fluid.CreateNewFace(40, 999, std::nullopt, FaceKind::OuterBoundary, {10, 20}));
    CHECK(fluid.GetCell(101).FaceIds().size() == 4);
    CHECK_THROWS_WITH("unknown face id 999", fluid.CreateNewCondition(2000, 999, "left"));

    // Geometry and topology rules.
    CHECK_THROWS_WITH("counterclockwise", fluid.CreateNewCell(300, {2, 0}, CellKind::Regular, {10, 40, 30, 20}));
    CHECK_THROWS_WITH("repeats", fluid.CreateNewCell(300, {2, 0}, CellKind::Regular, {10, 20, 30, 20}));
    CHECK_THROWS_WITH("needs a neighbour", fluid.CreateNewFace(40, 101, std::nullopt, FaceKind::Internal, {10, 30}));
    CHECK_THROWS_WITH("same cell", fluid.CreateNewFace(40, 101, 101, FaceKind::Internal, {10, 30}));
    CHECK_THROWS_WITH("only internal", fluid.CreateNewFace(40, 101, 205, FaceKind::EmbeddedWall, {10, 30}));
    CHECK_THROWS_WITH("same node", fluid.CreateNewFace(40, 101, std::nullopt, FaceKind::EmbeddedWall, {10, 10}));
    CHECK_THROWS_WITH("is internal", fluid.CreateNewCondition(2000, 7, "left"));
    CHECK_THROWS_WITH("already has condition 1003", fluid.CreateNewCondition(2000, 3, "left"));
    CHECK_THROWS_WITH("empty", fluid.CreateNewFace(41, 101, std::nullopt, FaceKind::EmbeddedWall, {10, 30}),
                      fluid.CreateNewCondition(2001, 41, ""));

    // State rules: creation on subparts, adds before freeze, freeze without conditions.
    CHECK_THROWS_WITH("submodel part", early.CreateNewNode(77, {3, 3}));
    CHECK_THROWS_WITH("before the root topology is frozen", early.AddCell(101));
    CHECK_THROWS_WITH("face 41 has no condition", fluid.FreezeTopology());
    CHECK(!fluid.IsTopologyFrozen());
    fluid.CreateNewCondition(2001, 41, "solid_wall");
    fluid.FreezeTopology();
    CHECK_THROWS_WITH("frozen", fluid.CreateNewNode(77, {3, 3}));
    CHECK_THROWS(early.FreezeTopology());

    // Unknown IDs on add.
    CHECK_THROWS_WITH("unknown cell id 102", early.AddCell(102));
    CHECK(early.CellIds().empty());
}

void test_independent_roots() {
    Model model;
    ModelPart& fluid = model.CreateModelPart("Fluid");
    ModelPart& other = model.CreateModelPart("Structure");
    cfd_test::build_two_cell_mesh(fluid);
    other.CreateNewNode(10, {7.0, 7.0});  // same ID, independent namespace
    other.FreezeTopology();
    CHECK(other.GetNode(10).Coordinates()[0] == 7.0);
    CHECK(fluid.GetNode(10).Coordinates()[0] == 0.0);

    // Cross-root references are rejected: Fluid's entities do not exist in Structure.
    ModelPart& sub = other.CreateSubModelPart("Sub");
    CHECK_THROWS_WITH("unknown cell id 101", sub.AddCell(101));
    CHECK_THROWS(other.GetNode(20));
    CHECK(sub.CellIds().empty());
}

}  // namespace

int main() {
    cfd_test::run("construction", test_construction_and_measures);
    cfd_test::run("submodel parts", test_submodel_parts);
    cfd_test::run("rejections", test_rejections);
    cfd_test::run("independent roots", test_independent_roots);
    return cfd_test::summary("test_model_part");
}
