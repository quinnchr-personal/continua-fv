#include "mesh/mesh.hpp"
#include <stdexcept>
#include <string>

continua::Mesh continua::make_line_mesh(const std::vector<double>& nodes, bool periodic) {

    if (nodes.size() < 2)
        throw std::runtime_error("Need at least 2 nodes");

    for (std::size_t i = 0; i < nodes.size() - 1; i++) {
        if (!(nodes[i + 1] > nodes[i]))
            throw std::runtime_error("Nodes must be increasing");
    }

    continua::Mesh m;
    m.dim = 1;
    m.n_cells = static_cast<int>(nodes.size()) - 1;
    m.n_faces = periodic ? m.n_cells : static_cast<int>(nodes.size());
    m.n_interior_faces = periodic ? m.n_faces : m.n_faces - 2;

    m.cell_volume.resize(m.n_cells);
    m.cell_centroid.resize(m.n_cells);
    for (int i = 0; i < m.n_cells; i++) {
        m.cell_volume[i] = nodes[i + 1] - nodes[i];
        m.cell_centroid[i][0] = 0.5 * (nodes[i + 1] + nodes[i]);
    }

    m.face_owner.resize(m.n_faces);
    m.face_neighbor.resize(m.n_faces);
    m.face_area.resize(m.n_faces);
    m.face_normal.resize(m.n_faces);
    m.face_centroid.resize(m.n_faces);
    m.face_delta.resize(m.n_faces);
    for (int i = 0; i < m.n_cells - 1; i++) {
        m.face_owner[i] = i;
        m.face_neighbor[i] = i + 1;
        m.face_area[i] = 1.0;
        m.face_normal[i][0] = 1.0;
        m.face_centroid[i][0] = nodes[i + 1];
        m.face_delta[i][0] = m.cell_centroid[i + 1][0] - m.cell_centroid[i][0];
    }

    const int left = m.n_interior_faces;
    const int right = m.n_interior_faces + 1;

    if (periodic) {
        m.face_owner[m.n_interior_faces - 1] = m.n_cells - 1;
        m.face_neighbor[m.n_interior_faces - 1] = 0;
        m.face_area[m.n_interior_faces - 1] = 1.0;
        m.face_normal[m.n_interior_faces - 1][0] = 1.0;
        m.face_centroid[m.n_interior_faces - 1][0] = nodes.back();
        m.face_delta[m.n_interior_faces - 1][0] =
            (m.cell_centroid[0][0] - nodes[0]) + nodes.back() - m.cell_centroid[m.n_cells - 1][0];
    } else {
        m.face_owner[left] = 0;
        m.face_owner[right] = m.n_cells - 1;
        m.face_neighbor[left] = -1;
        m.face_neighbor[right] = -1;
        m.face_area[left] = 1.0;
        m.face_area[right] = 1.0;
        m.face_normal[left][0] = -1.0;
        m.face_normal[right][0] = 1.0;
        m.face_centroid[left][0] = nodes[0];
        m.face_centroid[right][0] = nodes.back();
        m.face_delta[left][0] = nodes[0] - m.cell_centroid[0][0];
        m.face_delta[right][0] = nodes.back() - m.cell_centroid.back()[0];
        m.boundary_regions.push_back({"left", left, left + 1});
        m.boundary_regions.push_back({"right", right, right + 1});
    }

    return m;
}