#include "fv/residual.hpp"

#include "physics/burgers.hpp"

#include <algorithm> // std::fill

void continua::compute_residual(const continua::Mesh& mesh, std::span<const double> u,
                                std::span<double> R) {
    std::fill(R.begin(), R.end(), 0.0);

    for (int f = 0; f < mesh.n_interior_faces; f++) {
        const int o = mesh.face_owner[f];
        const int n = mesh.face_neighbor[f];
        const double normal = mesh.face_normal[f][0];
        const double flux = continua::rusanov_flux(u[o], u[n], normal) * mesh.face_area[f];
        R[o] -= flux / mesh.cell_volume[o];
        R[n] += flux / mesh.cell_volume[n];
    }
}