#include "solver/petsc_info.hpp"

namespace continua {

PetscErrorCode GetPetscInfo(PetscInfo* info) {
    PetscInt major = 0, minor = 0, subminor = 0;

    PetscFunctionBeginUser;
    // This call runs inside libpetsc, so it reports the library that was loaded.
    // The PETSC_VERSION_* macros below come from the headers this file was
    // compiled with. They differ only if the build mixed two PETSc installs.
    PetscCall(PetscGetVersionNumber(&major, &minor, &subminor, nullptr));

    info->major = static_cast<int>(major);
    info->minor = static_cast<int>(minor);
    info->subminor = static_cast<int>(subminor);
    info->headers_match_library = major == PETSC_VERSION_MAJOR && minor == PETSC_VERSION_MINOR &&
                                  subminor == PETSC_VERSION_SUBMINOR;
    info->debug = PetscDefined(USE_DEBUG) != 0;
    info->int_bytes = static_cast<int>(sizeof(PetscInt));
    info->scalar_bytes = static_cast<int>(sizeof(PetscScalar));
    PetscFunctionReturn(PETSC_SUCCESS);
}

} // namespace continua
