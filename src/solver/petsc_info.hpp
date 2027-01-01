#pragma once

#include <petscsys.h>

namespace continua {

/// Facts about the PETSc this program is running against.
struct PetscInfo {
    int major = 0; ///< version of the linked library, asked at run time
    int minor = 0;
    int subminor = 0;
    bool headers_match_library = false; ///< headers we compiled against have that same version
    bool debug = false;                 ///< PETSc was configured --with-debugging=1
    int int_bytes = 0;                  ///< sizeof(PetscInt): 4, or 8 with 64-bit indices
    int scalar_bytes = 0;               ///< sizeof(PetscScalar): 8 for real double precision
};

/// Fills `info`. Follows the PETSc calling convention: the return value is an
/// error code to wrap in PetscCall(), and results come back through pointers.
PetscErrorCode GetPetscInfo(PetscInfo* info);

} // namespace continua
