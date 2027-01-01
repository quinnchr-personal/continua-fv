// Smallest useful PETSc program. It checks that compiling, linking, the MPI
// launch and the options database all work. A real driver takes its place.
//
//   ./build/apps/hello_petsc
//   mpirun -n 4 ./build/apps/hello_petsc -n 16 -vec_view

#include "solver/petsc_info.hpp"

#include <petscvec.h>

#include <cmath>

static const char help[] = "Builds a parallel Vec of ones and checks its 2-norm.\n"
                           "  -n <int>   global size of the vector (default 8)\n"
                           "  -vec_view  print the vector\n";

int main(int argc, char** argv) {
    // Every PETSc call returns an error code. PetscCall() checks it and, on
    // failure, returns from the enclosing function with a traceback.
    PetscFunctionBeginUser;
    PetscCall(PetscInitialize(&argc, &argv, nullptr, help));

    const MPI_Comm comm = PETSC_COMM_WORLD;
    PetscMPIInt nranks = 0;
    PetscCallMPI(MPI_Comm_size(comm, &nranks));

    continua::PetscInfo info;
    PetscCall(continua::GetPetscInfo(&info));
    PetscCall(PetscPrintf(comm, "PETSc %d.%d.%d (%s build) on %d MPI rank(s)\n", info.major,
                          info.minor, info.subminor, info.debug ? "debug" : "optimized",
                          static_cast<int>(nranks)));

    // Options database: any -name value on the command line can be read here.
    PetscInt n = 8;
    PetscCall(PetscOptionsGetInt(nullptr, nullptr, "-n", &n, nullptr));

    // PETSC_DECIDE lets PETSc split the n entries across the ranks.
    Vec x = nullptr;
    PetscCall(VecCreate(comm, &x));
    PetscCall(VecSetSizes(x, PETSC_DECIDE, n));
    PetscCall(VecSetFromOptions(x));
    PetscCall(VecSet(x, 1.0));
    PetscCall(VecViewFromOptions(x, nullptr, "-vec_view"));

    PetscReal norm = 0.0;
    PetscCall(VecNorm(x, NORM_2, &norm));
    const double expected = std::sqrt(static_cast<double>(n));
    PetscCall(PetscPrintf(comm, "||x||_2 = %g, expected sqrt(%" PetscInt_FMT ") = %g\n",
                          static_cast<double>(norm), n, expected));
    PetscCheck(std::abs(static_cast<double>(norm) - expected) < 1e-12, comm, PETSC_ERR_PLIB,
               "Vec norm is wrong");

    // PETSc objects are not freed automatically: each Create needs a Destroy.
    PetscCall(VecDestroy(&x));
    PetscCall(PetscFinalize());
    return 0;
}
