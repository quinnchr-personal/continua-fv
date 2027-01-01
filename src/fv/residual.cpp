#include "fv/residual.hpp"

#include "physics/burgers.hpp"

#include <algorithm> // std::fill

void continua::compute_residual(const continua::Mesh& mesh, double nu, std::span<const double> u,
                                std::span<double> R) {
    std::fill(R.begin(), R.end(), 0.0);

    for (int f = 0; f < mesh.n_interior_faces; f++) {
        const int o = mesh.face_owner[f];
        const int n = mesh.face_neighbor[f];
        const double normal = mesh.face_normal[f][0];
        const double distance = mesh.face_delta[f][0] * normal;
        const double adv_flux = continua::rusanov_flux(u[o], u[n], normal);
        const double diff_flux = continua::diffusive_flux(u[o], u[n], distance, nu);
        const double total_flux = (adv_flux + diff_flux) * mesh.face_area[f];
        R[o] -= total_flux / mesh.cell_volume[o];
        R[n] += total_flux / mesh.cell_volume[n];
    }
}
