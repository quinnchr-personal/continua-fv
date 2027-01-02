#include "fv/reconstruction.hpp"
#include "fv/limiter.hpp"

#include <vector>

void continua::compute_slopes(const continua::Mesh& mesh, std::span<const double> u,
                              std::span<double> slope) {

    const int n_cells = mesh.n_cells;
    const int n_faces = mesh.n_interior_faces;

    std::vector<double> left(n_cells);
    std::vector<double> right(n_cells);

    for (int f = 0; f < n_faces; f++) {
        const int o = mesh.face_owner[f];
        const int n = mesh.face_neighbor[f];
        const double face_slope = (u[n] - u[o]) / mesh.face_delta[f][0];
        right[o] = face_slope;
        left[n] = face_slope;
    }

    for (int c = 0; c < n_cells; c++) {
        slope[c] = continua::minmod(left[c], right[c]);
    }
}
