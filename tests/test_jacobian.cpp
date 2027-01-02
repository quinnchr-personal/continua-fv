#include "fv/jacobian.hpp"
#include "mesh/mesh.hpp"

#include <gtest/gtest.h>
#include <petscmat.h>

#include <vector>

TEST(Jacobian, KnownValues) {
    const continua::Mesh m = continua::make_line_mesh({0.0, 1.0, 2.0, 3.0}, true);
    const std::vector<double> u = {1.0, 0.0, 0.0};
    const double nu = 0.1;

    Mat J = nullptr;
    ASSERT_EQ(MatCreateSeqAIJ(PETSC_COMM_SELF, 3, 3, 3, nullptr, &J), PETSC_SUCCESS);
    ASSERT_EQ(continua::compute_jacobian(m, nu, u, J), PETSC_SUCCESS);

    const double expected[3][3] = {{-2.2, 0.6, 0.6}, {1.6, -0.7, 0.1}, {0.6, 0.1, -0.7}};
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            PetscScalar value = 0.0;
            ASSERT_EQ(MatGetValue(J, i, j, &value), PETSC_SUCCESS);
            EXPECT_NEAR(value, expected[i][j], 1e-14);
        }
    }

    ASSERT_EQ(MatDestroy(&J), PETSC_SUCCESS);
}
