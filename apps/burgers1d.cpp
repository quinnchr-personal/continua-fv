#include "fv/jacobian.hpp"
#include "fv/residual.hpp"
#include "mesh/mesh.hpp"

#include <petscts.h>

#include <cmath>
#include <numbers>
#include <span>
#include <vector>

struct Problem {
    const continua::Mesh& mesh;
    double nu;
};

// PETSc calls this to get F = du/dt at the state U.
static PetscErrorCode rhs_function(TS, PetscReal, Vec U, Vec F, void* ctx) {
    const auto& prob = *static_cast<const Problem*>(ctx);
    const auto& mesh = prob.mesh;
    const auto nu = prob.nu;
    const auto n = static_cast<std::size_t>(mesh.n_cells);
    const PetscScalar* u = nullptr;
    PetscScalar* r = nullptr;

    PetscFunctionBeginUser;
    PetscCall(VecGetArrayRead(U, &u));
    PetscCall(VecGetArrayWrite(F, &r));
    continua::compute_residual(mesh, nu, std::span(u, n), std::span(r, n));
    PetscCall(VecRestoreArrayWrite(F, &r));
    PetscCall(VecRestoreArrayRead(U, &u));
    PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode rhs_jacobian(TS, PetscReal, Vec U, Mat A, Mat P, void* ctx) {
    const auto& prob = *static_cast<const Problem*>(ctx);
    const auto& mesh = prob.mesh;
    const auto nu = prob.nu;
    const auto n = static_cast<std::size_t>(mesh.n_cells);
    const PetscScalar* u = nullptr;

    PetscFunctionBeginUser;
    PetscCall(VecGetArrayRead(U, &u));
    PetscCall(continua::compute_jacobian(mesh, nu, std::span(u, n), P));
    PetscCall(VecRestoreArrayRead(U, &u));
    if (A != P) {
        PetscCall(MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY));
        PetscCall(MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY));
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}

int main(int argc, char** argv) {
    PetscFunctionBeginUser;
    PetscCall(PetscInitialize(&argc, &argv, nullptr, nullptr));
    PetscMPIInt size = 0;
    PetscCallMPI(MPI_Comm_size(PETSC_COMM_WORLD, &size));
    PetscCheck(size == 1, PETSC_COMM_WORLD, PETSC_ERR_WRONG_MPI_SIZE, "burgers1d runs on one rank");

    PetscInt n = 100;
    PetscCall(PetscOptionsGetInt(nullptr, nullptr, "-n", &n, nullptr));
    PetscCheck(n >= 2, PETSC_COMM_SELF, PETSC_ERR_ARG_OUTOFRANGE, "-n must be at least 2");
    PetscReal nu = 0.0;
    PetscCall(PetscOptionsGetReal(nullptr, nullptr, "-nu", &nu, nullptr));
    PetscCheck(nu >= 0, PETSC_COMM_SELF, PETSC_ERR_ARG_OUTOFRANGE, "-nu must not be negative");

    // create a periodic mesh with n + 1 evenly spaced nodes from 0 to 1
    std::vector<double> nodes(n + 1);
    for (int i = 0; i <= n; i++)
        nodes[i] = double(i) / n;
    const double dx = 1.0 / n;
    const continua::Mesh mesh = continua::make_line_mesh(nodes, true);
    Problem prob{mesh, nu};

    Vec u = nullptr;
    PetscCall(VecCreateSeq(PETSC_COMM_SELF, mesh.n_cells, &u));
    // initialize the solution u = 1 + 0.5 sin(2 pi x) at each cell centroid
    PetscScalar* a = nullptr;
    PetscCall(VecGetArrayWrite(u, &a));
    for (int i = 0; i < mesh.n_cells; i++)
        a[i] = 1.0 + 0.5 * std::sin(2 * std::numbers::pi * mesh.cell_centroid[i][0]);
    PetscCall(VecRestoreArrayWrite(u, &a));

    TS ts = nullptr;
    PetscCall(TSCreate(PETSC_COMM_SELF, &ts));
    PetscCall(TSSetType(ts, TSSSP));
    PetscCall(TSSetRHSFunction(ts, nullptr, rhs_function, &prob));

    Mat J = nullptr;
    PetscCall(MatCreateSeqAIJ(PETSC_COMM_SELF, mesh.n_cells, mesh.n_cells, 3, nullptr, &J));
    PetscCall(TSSetRHSJacobian(ts, J, J, rhs_jacobian, &prob));
    const double cfl = 0.4;
    const double max_speed = 1.5; // largest |u| in the initial condition
    const double dt = cfl / (max_speed / dx + 2.0 * nu / (dx * dx));
    PetscCall(TSSetTimeStep(ts, dt));
    PetscCall(TSSetMaxTime(ts, 0.25));
    PetscCall(TSSetExactFinalTime(ts, TS_EXACTFINALTIME_MATCHSTEP));
    PetscCall(TSSetFromOptions(ts));
    PetscCall(TSSolve(ts, u));

    // print the centroid and value of each cell
    const PetscScalar* result = nullptr;
    PetscCall(VecGetArrayRead(u, &result));
    for (int i = 0; i < mesh.n_cells; i++) {
        PetscCall(
            PetscPrintf(PETSC_COMM_SELF, "%.10g %.10g\n", mesh.cell_centroid[i][0], result[i]));
    }
    PetscCall(VecRestoreArrayRead(u, &result));

    PetscCall(TSDestroy(&ts));
    PetscCall(MatDestroy(&J));
    PetscCall(VecDestroy(&u));
    PetscCall(PetscFinalize());
    return 0;
}
