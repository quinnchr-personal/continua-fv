#include "mesh/mesh.hpp"

#include <gtest/gtest.h>

#include <stdexcept>
#include <vector>

// Uneven, and not starting at zero, on purpose: simpler meshes can hide mistakes.
const std::vector<double> nodes = {2.0, 2.1, 2.4, 3.0};

// The three checks below hold for any valid mesh, so each one runs on both the
// periodic and the non-periodic mesh.

// The outward normals of a cell, weighted by face area, add up to zero. A face
// normal points out of its owner and therefore into its neighbor.
void expect_closed_cells(const continua::Mesh& m) {
    std::vector<double> sum(m.n_cells, 0.0);
    for (int f = 0; f < m.n_faces; ++f) {
        const double outward = m.face_normal[f][0] * m.face_area[f];
        sum.at(m.face_owner[f]) += outward;
        if (f < m.n_interior_faces)
            sum.at(m.face_neighbor[f]) -= outward;
    }
    for (int c = 0; c < m.n_cells; ++c)
        EXPECT_NEAR(sum[c], 0.0, 1e-14) << "cell " << c;
}

// The step across a face points the same way as the face normal.
void expect_delta_along_normal(const continua::Mesh& m) {
    for (int f = 0; f < m.n_faces; ++f)
        EXPECT_GT(m.face_delta[f][0] * m.face_normal[f][0], 0.0) << "face " << f;
}

// The cells fill the domain: their volumes add up to its length.
void expect_volumes_fill_domain(const continua::Mesh& m) {
    double total = 0.0;
    for (const double volume : m.cell_volume)
        total += volume;
    EXPECT_NEAR(total, nodes.back() - nodes.front(), 1e-14);
}

TEST(LineMesh, NonPeriodicCounts) {
    const continua::Mesh m = continua::make_line_mesh(nodes);
    EXPECT_EQ(m.n_cells, 3);
    EXPECT_EQ(m.n_faces, 4);
    EXPECT_EQ(m.n_interior_faces, 2);
    EXPECT_EQ(m.boundary_regions.size(), 2u);
}

TEST(LineMesh, PeriodicWrapFace) {
    const continua::Mesh m = continua::make_line_mesh(nodes, true);
    ASSERT_EQ(m.n_faces, 3);
    EXPECT_EQ(m.n_interior_faces, 3);
    EXPECT_TRUE(m.boundary_regions.empty());

    EXPECT_EQ(m.face_owner[2], 2);
    EXPECT_EQ(m.face_neighbor[2], 0);
    EXPECT_NEAR(m.face_delta[2][0], 0.35, 1e-14);
}

TEST(LineMesh, RejectsRepeatedNode) {
    EXPECT_THROW(continua::make_line_mesh({0.0, 0.5, 0.5, 1.0}), std::runtime_error);
}

TEST(LineMesh, CellsAreClosed) {
    {
        SCOPED_TRACE("non-periodic");
        expect_closed_cells(continua::make_line_mesh(nodes));
    }
    {
        SCOPED_TRACE("periodic");
        expect_closed_cells(continua::make_line_mesh(nodes, true));
    }
}

TEST(LineMesh, DeltaPointsAlongNormal) {
    {
        SCOPED_TRACE("non-periodic");
        expect_delta_along_normal(continua::make_line_mesh(nodes));
    }
    {
        SCOPED_TRACE("periodic");
        expect_delta_along_normal(continua::make_line_mesh(nodes, true));
    }
}

TEST(LineMesh, VolumesFillDomain) {
    {
        SCOPED_TRACE("non-periodic");
        expect_volumes_fill_domain(continua::make_line_mesh(nodes));
    }
    {
        SCOPED_TRACE("periodic");
        expect_volumes_fill_domain(continua::make_line_mesh(nodes, true));
    }
}
