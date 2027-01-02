#pragma once

#include <petscmat.h>

#include "mesh/mesh.hpp"

#include <span>

namespace continua {

/// Fills J with dR/du, the derivative of compute_residual at the cell values u,
/// with the slopes taken as zero. J has one row and one column per cell.
PetscErrorCode compute_jacobian(const continua::Mesh& mesh, double nu, std::span<const double> u,
                                Mat J);

} // namespace continua
