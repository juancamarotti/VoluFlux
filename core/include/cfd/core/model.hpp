#pragma once
/// @file
/// @brief Top-level container of root model parts.

#include <map>
#include <memory>
#include <string>

#include "cfd/core/model_part.hpp"

namespace cfd {

/// @brief Owns named root model parts, e.g. `Fluid` and later `Structure`.
///
/// Different roots have independent entities and ID namespaces. Parts are
/// addressed by dotted paths such as `"Fluid.SolidWall"`. The model must
/// outlive every solver and field that refers to its parts. Not copyable.
///
/// @code
/// cfd::Model model;
/// cfd::ModelPart& fluid = model.CreateModelPart("Fluid");
/// // ... build the mesh, then fluid.FreezeTopology() ...
/// cfd::ModelPart& wall = fluid.CreateSubModelPart("SolidWall");
/// @endcode
class Model {
public:
    /// @brief Empty model.
    Model() = default;
    Model(const Model&) = delete;
    Model& operator=(const Model&) = delete;
    ~Model();

    /// @brief Create an empty root model part.
    /// @param name Non-empty, without `'.'`, unique among the roots.
    /// @throws std::invalid_argument for an invalid or duplicate name.
    ModelPart& CreateModelPart(const std::string& name);

    /// @brief Find a root or nested part by dotted path.
    /// @throws std::out_of_range if any path component does not exist.
    ModelPart& GetModelPart(const std::string& path);
    /// @copydoc GetModelPart(const std::string&)
    const ModelPart& GetModelPart(const std::string& path) const;

    /// @brief True if the dotted path names an existing part.
    bool HasModelPart(const std::string& path) const;

private:
    std::map<std::string, std::unique_ptr<ModelPart>> roots_;  ///< Root parts by name.
};

}  // namespace cfd
