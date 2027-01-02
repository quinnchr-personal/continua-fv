# The continua library: everything except the drivers in apps/.
#
# To add code, create the file under src/<layer>/ and list it here. Sources are
# listed by hand, not globbed, so that adding a file re-runs CMake.
add_library(continua
  fv/jacobian.cpp
  fv/reconstruction.cpp
  fv/residual.cpp
  mesh/mesh.cpp
  solver/petsc_info.cpp
)
add_library(continua::continua ALIAS continua)

# src/ is the include root: #include "solver/petsc_info.hpp"
target_include_directories(continua PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

target_link_libraries(continua
  PUBLIC PkgConfig::PETSC MPI::MPI_CXX
  PRIVATE continua_warnings
)

if(CONTINUA_SANITIZE)
  # An INTERFACE source is compiled into each executable that links continua,
  # which is where the sanitizer runtime looks for its default options.
  target_sources(continua INTERFACE ${PROJECT_SOURCE_DIR}/cmake/sanitizer_defaults.cpp)
endif()
