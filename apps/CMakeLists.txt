# Drivers: one executable per source file, each linking the continua library.
add_executable(hello_petsc hello_petsc.cpp)
add_executable(burgers1d burgers1d.cpp)
target_link_libraries(hello_petsc PRIVATE continua::continua continua_warnings)
target_link_libraries(burgers1d PRIVATE continua::continua continua_warnings)
