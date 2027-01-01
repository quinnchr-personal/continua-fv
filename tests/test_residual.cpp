#include "fv/residual.hpp"

#include <gtest/gtest.h>

#include <vector>

TEST(Residual, KnownValues) {
    const continua::Mesh m = continua::make_line_mesh({0.0, 1.0, 2.0, 3.0}, true);
    const std::vector<double> u = {1.0, 0.0, 0.0};
    std::vector<double> R(3, 99.0); // nonzero, to catch a missing reset
    continua::compute_residual(m, u, R);

    EXPECT_DOUBLE_EQ(R[0], -1.0);
    EXPECT_DOUBLE_EQ(R[1], 0.75);
    EXPECT_DOUBLE_EQ(R[2], 0.25);
}

TEST(Residual, ConstantStateIsSteady) {
    const continua::Mesh m = continua::make_line_mesh({2.0, 2.1, 2.4, 3.0}, true);
    const std::vector<double> u = {2.0, 2.0, 2.0};
    std::vector<double> R(3, 99.0); // nonzero, to catch a missing reset
    continua::compute_residual(m, u, R);

    EXPECT_DOUBLE_EQ(R[0], 0.0);
    EXPECT_DOUBLE_EQ(R[1], 0.0);
    EXPECT_DOUBLE_EQ(R[2], 0.0);
}

TEST(Residual, IsConservative) {
    const continua::Mesh m = continua::make_line_mesh({2.0, 2.1, 2.4, 3.0}, true);
    const std::vector<double> u = {1.0, -2.0, 0.5};
    std::vector<double> R(3, 99.0); // nonzero, to catch a missing reset
    continua::compute_residual(m, u, R);

    double sum = 0;
    for (int c = 0; c < 3; c++) {
        sum += R[c] * m.cell_volume[c];
    }

    EXPECT_NEAR(sum, 0.0, 1e-12);
}