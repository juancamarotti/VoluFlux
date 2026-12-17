#pragma once
/// Hand-built meshes for tests. IDs are deliberately non-consecutive.

#include "cfd/core/model_part.hpp"

namespace cfd_test {

/// @brief Two unit squares side by side: cell 101 on [0,1]x[0,1], cell 205 on [1,2]x[0,1].
///
///   n40 ---- n30 ---- n60
///    |  101   |  205   |
///   n10 ---- n20 ---- n50
///
/// Internal face 7 (n20 -> n30, normal +x). Outer faces 3, 11, 13 (cell 101)
/// and 17, 19, 23 (cell 205) with conditions 1003, 1011, ... carrying side tags.
inline void build_two_cell_mesh(cfd::ModelPart& root, bool freeze = true) {
    using cfd::CellKind;
    using cfd::FaceKind;
    root.CreateNewNode(10, {0.0, 0.0});
    root.CreateNewNode(20, {1.0, 0.0});
    root.CreateNewNode(30, {1.0, 1.0});
    root.CreateNewNode(40, {0.0, 1.0});
    root.CreateNewNode(50, {2.0, 0.0});
    root.CreateNewNode(60, {2.0, 1.0});
    root.CreateNewCell(101, {0, 0}, CellKind::Regular, {10, 20, 30, 40});
    root.CreateNewCell(205, {1, 0}, CellKind::Regular, {20, 50, 60, 30});
    root.CreateNewFace(7, 101, 205, FaceKind::Internal, {20, 30});
    root.CreateNewFace(3, 101, std::nullopt, FaceKind::OuterBoundary, {10, 20});
    root.CreateNewFace(11, 101, std::nullopt, FaceKind::OuterBoundary, {40, 10});
    root.CreateNewFace(13, 101, std::nullopt, FaceKind::OuterBoundary, {30, 40});
    root.CreateNewFace(17, 205, std::nullopt, FaceKind::OuterBoundary, {20, 50});
    root.CreateNewFace(19, 205, std::nullopt, FaceKind::OuterBoundary, {50, 60});
    root.CreateNewFace(23, 205, std::nullopt, FaceKind::OuterBoundary, {60, 30});
    root.CreateNewCondition(1003, 3, "bottom");
    root.CreateNewCondition(1011, 11, "left");
    root.CreateNewCondition(1013, 13, "top");
    root.CreateNewCondition(1017, 17, "bottom");
    root.CreateNewCondition(1019, 19, "right");
    root.CreateNewCondition(1023, 23, "top");
    if (freeze) root.FreezeTopology();
}

}  // namespace cfd_test
