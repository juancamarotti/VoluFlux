#pragma once
/// @file
/// @brief Geometric consistency checks on a built mesh.

#include "cfd/core/model_part.hpp"
#include "cfd/core/types.hpp"

namespace cfd::fv {

/// @brief Closure vector `Σ A_f n_if` of one cell over all its faces.
///
/// Uses the stored normal for faces the cell owns and its negative for faces
/// where it is the neighbour. Zero (to round-off) for a closed cell.
/// @param part Model part containing the cell and its faces.
/// @param cell Cell ID.
/// @throws std::out_of_range if the cell or one of its faces is not in `part`.
Vec2 closure_vector(const ModelPart& part, CellId cell);

}  // namespace cfd::fv
