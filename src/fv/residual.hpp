#pragma once

#include "mesh/mesh.hpp"

#include <span>

namespace continua {

/// Fills R with du/dt in every cell, given the cell values u. Both have one
/// entry per cell. Interior faces only, so the mesh must be periodic for now.
void compute_residual(const continua::Mesh& mesh, double nu, std::span<const double> u,
                      std::span<double> R);

} // namespace continua