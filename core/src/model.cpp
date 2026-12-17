#include "cfd/core/model.hpp"

#include <stdexcept>

namespace cfd {

Model::~Model() = default;

ModelPart& Model::CreateModelPart(const std::string& name) {
    if (roots_.count(name)) throw std::invalid_argument("Model: root model part '" + name + "' already exists");
    std::unique_ptr<ModelPart> part(new ModelPart(name, nullptr));  // validates the name
    return *roots_.emplace(name, std::move(part)).first->second;
}

ModelPart& Model::GetModelPart(const std::string& path) {
    return const_cast<ModelPart&>(static_cast<const Model&>(*this).GetModelPart(path));
}

const ModelPart& Model::GetModelPart(const std::string& path) const {
    const std::size_t dot = path.find('.');
    const std::string root_name = path.substr(0, dot);
    const auto it = roots_.find(root_name);
    if (it == roots_.end()) throw std::out_of_range("Model: no root model part '" + root_name + "'");
    const ModelPart* part = it->second.get();
    std::size_t start = dot;
    while (start != std::string::npos) {
        const std::size_t next = path.find('.', start + 1);
        part = &part->GetSubModelPart(path.substr(start + 1, next == std::string::npos ? next : next - start - 1));
        start = next;
    }
    return *part;
}

bool Model::HasModelPart(const std::string& path) const {
    try {
        (void)GetModelPart(path);
        return true;
    } catch (const std::out_of_range&) {
        return false;
    }
}

}  // namespace cfd
