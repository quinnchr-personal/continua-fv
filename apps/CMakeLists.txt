# Drivers: one executable per source file, each linking the continua library.
add_executable(hello_petsc hello_petsc.cpp)
target_link_libraries(hello_petsc PRIVATE continua::continua continua_warnings)
