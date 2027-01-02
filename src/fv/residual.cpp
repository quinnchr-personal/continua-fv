#include "fv/residual.hpp"

#include "physics/burgers.hpp"

#include "fv/reconstruction.hpp"

#include <algorithm> // std::fill
#include <vector>

void continua::compute_residual(const continua::Mesh& mesh, double nu, std::span<const double> u,
                                std::span<double> R) {
    std::fill(R.begin(), R.end(), 0.0);

    std::vector<double> slope(mesh.n_cells);
    continua::compute_slopes(mesh, u, slope);

    for (int f = 0; f < mesh.n_interior_faces; f++) {
        const int o = mesh.face_owner[f];
        const int n = mesh.face_neighbor[f];
        const double normal = mesh.face_normal[f][0];
        const double distance = mesh.face_delta[f][0] * normal;
        const double dx_owner = mesh.face_centroid[f][0] - mesh.cell_centroid[o][0];
        const double dx_neighbor = dx_owner - mesh.face_delta[f][0];
        const double u_owner = u[o] + slope[o] * dx_owner;
        const double u_neighbor = u[n] + slope[n] * dx_neighbor;
        const double adv_flux = continua::rusanov_flux(u_owner, u_neighbor, normal);
        const double diff_flux = continua::diffusive_flux(u[o], u[n], distance, nu);
        const double total_flux = (adv_flux + diff_flux) * mesh.face_area[f];
        R[o] -= total_flux / mesh.cell_volume[o];
        R[n] += total_flux / mesh.cell_volume[n];
    }
}
