# continua-fv

A finite volume code written from scratch in C++20 on top of PETSc.

## Build and test

Needs CMake 3.20 or newer, a C++20 compiler, MPI, PETSc and GoogleTest.

```sh
cmake -S . -B build -DPETSC_DIR=$HOME/dv/petsc -DPETSC_ARCH=arch-linux-c-debug
cmake --build build -j
ctest --test-dir build --output-on-failure
```

`PETSC_DIR` and `PETSC_ARCH` are stored in `build/`, so after the first configure
`cmake --build build` is enough. The configure output has a line
`Using PETSc <version> from <path>`; check it names the PETSc you meant. To
switch PETSc, use a new build directory.

## Run

```sh
./build/apps/hello_petsc
mpirun -n 4 ./build/apps/hello_petsc -n 16 -vec_view
```

## Sanitizer build

A second build directory whose programs check their own memory accesses as
they run. Slower, and worth running the tests in regularly.

```sh
cmake -S . -B build-san -DPETSC_DIR=$HOME/dv/petsc -DPETSC_ARCH=arch-linux-c-debug -DCONTINUA_SANITIZE=ON
cmake --build build-san -j
ctest --test-dir build-san --output-on-failure
```

## Layout

| Path | Contents |
|---|---|
| `apps/` | Drivers, one executable per file |
| `src/` | The `continua` library; also the include root |
| `tests/` | GoogleTest unit tests, run through CTest |
| `cmake/` | Build support files |
