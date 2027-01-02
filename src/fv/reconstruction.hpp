#pragma once

#include "mesh/mesh.hpp"

#include <span>

namespace continua {

/// Fills slope with a limited du/dx in every cell, given the cell values u.
/// Both have one entry per cell. 1D periodic meshes only, for now.
void compute_slopes(const continua::Mesh& mesh, std::span<const double> u, std::span<double> slope);

} // namespace continua
