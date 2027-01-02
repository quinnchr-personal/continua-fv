find_package(GTest REQUIRED)
include(GoogleTest)

# One test binary. To add tests, create test_<topic>.cpp and list it here.
add_executable(unit_tests
  main.cpp
  test_jacobian.cpp
  test_reconstruction.cpp
  test_limiter.cpp
  test_residual.cpp
  test_mesh.cpp
  test_burgers.cpp
  test_petsc_info.cpp
)
target_link_libraries(unit_tests PRIVATE continua::continua GTest::gtest continua_warnings)

# Registers each TEST() with CTest by name. PRE_TEST asks the binary for its
# list of tests when ctest runs, not while building.
gtest_discover_tests(unit_tests DISCOVERY_MODE PRE_TEST)

# Smoke test: hello_petsc starts under MPI on two ranks and exits cleanly.
add_test(NAME hello_petsc_np2
  COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:hello_petsc> ${MPIEXEC_POSTFLAGS} -n 16)

# The driver converges to the exact solution at second order, without viscosity
# and with it. The inviscid order is a little lower because minmod flattens the
# solution at its peak and valley. The viscous run goes past the time when the
# inviscid one shocks.
find_package(Python3 REQUIRED COMPONENTS Interpreter)
add_test(NAME burgers1d_convergence
  COMMAND Python3::Interpreter ${PROJECT_SOURCE_DIR}/scripts/convergence.py
          --driver $<TARGET_FILE:burgers1d> --cells 50 100 200 --min-order 1.8)
add_test(NAME burgers1d_viscous_convergence
  COMMAND Python3::Interpreter ${PROJECT_SOURCE_DIR}/scripts/convergence.py
          --driver $<TARGET_FILE:burgers1d> --nu 0.05 --time 0.5
          --cells 50 100 200 --min-order 1.9)

# The same viscous problem with implicit time steps: Crank-Nicolson and the
# Jacobian from compute_jacobian. The steps shrink with the cells, so that the
# error in time falls at second order too.
add_test(NAME burgers1d_implicit_convergence
  COMMAND Python3::Interpreter ${PROJECT_SOURCE_DIR}/scripts/convergence.py
          --driver $<TARGET_FILE:burgers1d> --nu 0.05 --time 0.5
          --options "-ts_type cn -pc_type lu" --dt-per-dx 1
          --cells 50 100 200 --min-order 1.9)
