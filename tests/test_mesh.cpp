#include "mesh/mesh.hpp"

#include <gtest/gtest.h>

#include <stdexcept>
#include <vector>

// Uneven on purpose: a uniform mesh can hide mistakes.
const std::vector<double> nodes = {0.0, 0.1, 0.4, 1.0};

TEST(LineMesh, NonPeriodicCounts)
{
  const continua::Mesh m = continua::make_line_mesh(nodes);
  EXPECT_EQ(m.n_cells, 3);
  EXPECT_EQ(m.n_faces, 4);
  EXPECT_EQ(m.n_interior_faces, 2);
  EXPECT_EQ(m.boundary_regions.size(), 2u);
}

TEST(LineMesh, PeriodicWrapFace)
{
  const continua::Mesh m = continua::make_line_mesh(nodes, true);
  ASSERT_EQ(m.n_faces, 3);
  EXPECT_EQ(m.n_interior_faces, 3);
  EXPECT_TRUE(m.boundary_regions.empty());

  EXPECT_EQ(m.face_owner[2], 2);
  EXPECT_EQ(m.face_neighbor[2], 0);
  EXPECT_NEAR(m.face_delta[2][0], 0.35, 1e-14);
}

TEST(LineMesh, RejectsRepeatedNode)
{
  EXPECT_THROW(continua::make_line_mesh({0.0, 0.5, 0.5, 1.0}), std::runtime_error);
}