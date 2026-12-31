cmake_minimum_required(VERSION 3.20)
project(continua_fv VERSION 0.1.0 LANGUAGES CXX)

# ---- Build settings ---------------------------------------------------------
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Debug CACHE STRING "Debug, Release, RelWithDebInfo or MinSizeRel" FORCE)
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON) # build/compile_commands.json, for clangd and VS Code

option(CONTINUA_BUILD_TESTS "Build the unit tests" ON)
option(CONTINUA_SANITIZE "Instrument with AddressSanitizer and UndefinedBehaviorSanitizer" OFF)

# ---- PETSc ------------------------------------------------------------------
# PETSc is found through its pkg-config file. Say which PETSc you mean with
# -DPETSC_DIR=... (plus -DPETSC_ARCH=... for an in-tree build), or export the
# two variables before the first configure. The answer is cached, so start from
# a fresh build directory to switch to another PETSc.
set(PETSC_DIR "$ENV{PETSC_DIR}" CACHE PATH "PETSc root directory")
set(PETSC_ARCH "$ENV{PETSC_ARCH}" CACHE STRING "PETSc build arch; empty for a prefix install")

find_package(PkgConfig REQUIRED)
if(PETSC_DIR)
  set(_petsc_pc_dir "${PETSC_DIR}/${PETSC_ARCH}/lib/pkgconfig")
  if(NOT EXISTS "${_petsc_pc_dir}/PETSc.pc")
    # Without this check a typo would fall through to any system-wide PETSc.
    message(FATAL_ERROR "No PETSc.pc in ${_petsc_pc_dir}. Check PETSC_DIR and PETSC_ARCH.")
  endif()
  set(ENV{PKG_CONFIG_PATH} "${_petsc_pc_dir}:$ENV{PKG_CONFIG_PATH}")
else()
  message(WARNING "PETSC_DIR is not set: using whichever PETSc pkg-config finds first.")
endif()
pkg_check_modules(PETSC REQUIRED IMPORTED_TARGET PETSc)
pkg_get_variable(PETSC_PREFIX PETSc prefix)
message(STATUS "Using PETSc ${PETSC_VERSION} from ${PETSC_PREFIX}")

# PETSc's pkg-config file assumes the MPI compiler wrappers, so it carries no
# MPI flags of its own. Ask CMake for them instead of compiling with mpicxx.
set(MPI_CXX_SKIP_MPICXX ON) # the C API is all we need, not the old C++ bindings
find_package(MPI REQUIRED COMPONENTS CXX)

# ---- Compiler flags for our own code -----------------------------------------
# An INTERFACE target, so the warnings apply to targets that link it and never
# to third-party code.
add_library(continua_warnings INTERFACE)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  # -Wno-sign-conversion: indices here are signed ints, as in PETSc, while
  # std::vector takes unsigned ones. Clang's -Wconversion would otherwise warn
  # at every v[i]. GCC's -Wconversion does not include that check in C++.
  target_compile_options(continua_warnings INTERFACE
    -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wno-sign-conversion)
endif()

# Sanitizers make the program check itself as it runs: reads and writes outside
# an array, use after free, signed overflow and similar. Roughly 2x slower, so
# keep a separate build directory for it. Leak checking is off; the reason is in
# cmake/sanitizer_defaults.cpp.
if(CONTINUA_SANITIZE)
  add_compile_options(-fsanitize=address,undefined -fno-sanitize-recover=undefined
                      -fno-omit-frame-pointer)
  add_link_options(-fsanitize=address,undefined)
endif()

# ---- Targets ----------------------------------------------------------------
add_subdirectory(src)
add_subdirectory(apps)

if(CONTINUA_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
