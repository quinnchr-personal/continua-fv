#include "solver/petsc_info.hpp"

#include <gtest/gtest.h>
#include <petscvec.h>

#include <cmath>

// Inside a TEST there is no PetscErrorCode to return, so PetscCall() does not
// fit. Compare each error code against PETSC_SUCCESS instead.

TEST(PetscInfo, HeadersMatchLinkedLibrary) {
    continua::PetscInfo info;
    ASSERT_EQ(continua::GetPetscInfo(&info), PETSC_SUCCESS);
    EXPECT_TRUE(info.headers_match_library)
        << "compiled against PETSc " << PETSC_VERSION_MAJOR << "." << PETSC_VERSION_MINOR << "."
        << PETSC_VERSION_SUBMINOR << " but running " << info.major << "." << info.minor << "."
        << info.subminor;
}

TEST(PetscInfo, ScalarsAreRealDoubles) {
    continua::PetscInfo info;
    ASSERT_EQ(continua::GetPetscInfo(&info), PETSC_SUCCESS);
    EXPECT_EQ(info.scalar_bytes, static_cast<int>(sizeof(double)));
}

// Template for tests that use PETSc objects.
TEST(PetscSmoke, VecOfOnesHasNormSqrtN) {
    const PetscInt n = 25;
    Vec x = nullptr;
    ASSERT_EQ(VecCreateSeq(PETSC_COMM_SELF, n, &x), PETSC_SUCCESS);
    ASSERT_EQ(VecSet(x, 1.0), PETSC_SUCCESS);

    PetscReal norm = 0.0;
    ASSERT_EQ(VecNorm(x, NORM_2, &norm), PETSC_SUCCESS);
    EXPECT_DOUBLE_EQ(static_cast<double>(norm), std::sqrt(static_cast<double>(n)));

    ASSERT_EQ(VecDestroy(&x), PETSC_SUCCESS);
}
