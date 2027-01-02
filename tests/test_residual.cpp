#include "fv/residual.hpp"

#include <gtest/gtest.h>

#include <vector>

TEST(Residual, KnownValues) {
    const continua::Mesh m = continua::make_line_mesh({0.0, 1.0, 2.0, 3.0}, true);
    const std::vector<double> u = {1.0, 0.0, 0.0};
    std::vector<double> R(3, 99.0); // nonzero, to catch a missing reset
    const double nu = 0.0;
    continua::compute_residual(m, nu, u, R);

    EXPECT_DOUBLE_EQ(R[0], -1.0);
    EXPECT_DOUBLE_EQ(R[1], 0.75);
    EXPECT_DOUBLE_EQ(R[2], 0.25);
}

// The slopes are 1, 0, -1, 0. Cell 0 has a nonzero slope so that the offset
// through the periodic face matters.
TEST(Residual, ReconstructionKnownValues) {
    const continua::Mesh m = continua::make_line_mesh({0.0, 1.0, 2.0, 3.0, 4.0}, true);
    const std::vector<double> u = {1.0, 2.0, 1.0, 0.0};
    std::vector<double> R(4, 99.0); // nonzero, to catch a missing reset
    const double nu = 0.0;
    continua::compute_residual(m, nu, u, R);

    EXPECT_DOUBLE_EQ(R[0], -1.125);
    EXPECT_DOUBLE_EQ(R[1], -1.0);
    EXPECT_DOUBLE_EQ(R[2], 1.875);
    EXPECT_DOUBLE_EQ(R[3], 0.25);
}

TEST(Residual, ConstantStateIsSteady) {
    const continua::Mesh m = continua::make_line_mesh({2.0, 2.1, 2.4, 3.0}, true);
    const std::vector<double> u = {2.0, 2.0, 2.0};
    std::vector<double> R(3, 99.0); // nonzero, to catch a missing reset
    const double nu = 0.1;
    continua::compute_residual(m, nu, u, R);

    EXPECT_DOUBLE_EQ(R[0], 0.0);
    EXPECT_DOUBLE_EQ(R[1], 0.0);
    EXPECT_DOUBLE_EQ(R[2], 0.0);
}

TEST(Residual, IsConservative) {
    const continua::Mesh m = continua::make_line_mesh({2.0, 2.1, 2.4, 3.0}, true);
    const std::vector<double> u = {1.0, -2.0, 0.5};
    std::vector<double> R(3, 99.0); // nonzero, to catch a missing reset
    const double nu = 0.1;
    continua::compute_residual(m, nu, u, R);

    double sum = 0;
    for (int c = 0; c < 3; c++) {
        sum += R[c] * m.cell_volume[c];
    }

    EXPECT_NEAR(sum, 0.0, 1e-12);
}

TEST(Residual, DiffusionKnownValues) {
    const continua::Mesh m = continua::make_line_mesh({0.0, 1.0, 2.0, 3.0}, true);
    const std::vector<double> u = {1.0, 0.0, 0.0};
    std::vector<double> R(3, 99.0); // nonzero, to catch a missing reset
    const double nu = 0.1;
    continua::compute_residual(m, nu, u, R);

    EXPECT_NEAR(R[0], -1.2, 1e-14);
    EXPECT_NEAR(R[1], 0.85, 1e-14);
    EXPECT_NEAR(R[2], 0.35, 1e-14);
}
