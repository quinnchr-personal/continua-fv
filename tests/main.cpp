// Entry point of the test binary. PETSc, and with it MPI, is initialised once
// here, so any test can create Vecs, Mats and solvers.

#include <gtest/gtest.h>
#include <petscsys.h>

int main(int argc, char** argv) {
    // GoogleTest goes first: it removes its own --gtest_* flags from argv, and
    // PETSc reads whatever is left into its options database.
    ::testing::InitGoogleTest(&argc, argv);

    // CTest first runs this binary with --gtest_list_tests to learn the test
    // names. Nothing executes then, so skip the MPI start-up, which can outlast
    // CTest's five-second limit for that step.
    if (GTEST_FLAG_GET(list_tests))
        return RUN_ALL_TESTS();

    if (PetscInitialize(&argc, &argv, nullptr, nullptr) != PETSC_SUCCESS)
        return 1;

    const int result = RUN_ALL_TESTS();

    if (PetscFinalize() != PETSC_SUCCESS)
        return 1;
    return result;
}
