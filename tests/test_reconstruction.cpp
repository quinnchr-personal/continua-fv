#include "fv/reconstruction.hpp"
#include "mesh/mesh.hpp"

#include <gtest/gtest.h>

#include <vector>

// A cell next to a jump stays flat, so its face values cannot overshoot.
TEST(Reconstruction, StepHasZeroSlopes) {
    const continua::Mesh mesh = continua::make_line_mesh({0.0, 1.0, 2.0, 3.0, 4.0}, true);
    const std::vector<double> u = {1.0, 1.0, 0.0, 0.0};
    std::vector<double> slope(4, 99.0); // nonzero, to catch a cell that is never written
    continua::compute_slopes(mesh, u, slope);

    EXPECT_DOUBLE_EQ(slope[0], 0.0);
    EXPECT_DOUBLE_EQ(slope[1], 0.0);
    EXPECT_DOUBLE_EQ(slope[2], 0.0);
    EXPECT_DOUBLE_EQ(slope[3], 0.0);
}

// Rising and falling slopes, flat at the valley and the peak. The cells are 0.5
// wide, so a missing division by the distance gives 1 instead of 2.
TEST(Reconstruction, KnownSlopes) {
    const continua::Mesh mesh = continua::make_line_mesh({0.0, 0.5, 1.0, 1.5, 2.0}, true);
    const std::vector<double> u = {0.0, 1.0, 2.0, 1.0};
    std::vector<double> slope(4, 99.0);
    continua::compute_slopes(mesh, u, slope);

    EXPECT_DOUBLE_EQ(slope[0], 0.0);
    EXPECT_DOUBLE_EQ(slope[1], 2.0);
    EXPECT_DOUBLE_EQ(slope[2], 0.0);
    EXPECT_DOUBLE_EQ(slope[3], -2.0);
}

// The face slopes are 3, -2.11 and, across the periodic face, 1. Cell 0 takes
// that last one, so it is right only if the distance through the face is.
TEST(Reconstruction, UnevenPeriodicMesh) {
    const continua::Mesh mesh = continua::make_line_mesh({2.0, 2.1, 2.4, 3.0}, true);
    const std::vector<double> u = {1.0, 1.6, 0.65};
    std::vector<double> slope(3, 99.0);
    continua::compute_slopes(mesh, u, slope);

    EXPECT_NEAR(slope[0], 1.0, 1e-12);
    EXPECT_DOUBLE_EQ(slope[1], 0.0);
    EXPECT_DOUBLE_EQ(slope[2], 0.0);
}
