#include "fv/jacobian.hpp"
#include "physics/burgers.hpp"

#include <petscmat.h>

#include "mesh/mesh.hpp"

#include <span>

PetscErrorCode continua::compute_jacobian(const continua::Mesh& mesh, double nu,
                                          std::span<const double> u, Mat J) {

    PetscFunctionBeginUser;

    PetscCall(MatZeroEntries(J));

    for (int f = 0; f < mesh.n_interior_faces; f++) {
        const int o = mesh.face_owner[f];
        const int n = mesh.face_neighbor[f];
        const double normal = mesh.face_normal[f][0];
        const double distance = mesh.face_delta[f][0] * normal;
        const continua::FluxDerivatives df = continua::diffusive_flux_derivatives(distance, nu);
        const continua::FluxDerivatives da = continua::rusanov_flux_derivatives(u[o], u[n], normal);
        const double dL = (da.dL + df.dL) * mesh.face_area[f];
        const double dR = (da.dR + df.dR) * mesh.face_area[f];
        PetscCall(MatSetValue(J, o, o, -dL / mesh.cell_volume[o], ADD_VALUES));
        PetscCall(MatSetValue(J, o, n, -dR / mesh.cell_volume[o], ADD_VALUES));
        PetscCall(MatSetValue(J, n, o, dL / mesh.cell_volume[n], ADD_VALUES));
        PetscCall(MatSetValue(J, n, n, dR / mesh.cell_volume[n], ADD_VALUES));
    }
    PetscCall(MatAssemblyBegin(J, MAT_FINAL_ASSEMBLY));
    PetscCall(MatAssemblyEnd(J, MAT_FINAL_ASSEMBLY));

    PetscFunctionReturn(PETSC_SUCCESS);
}
