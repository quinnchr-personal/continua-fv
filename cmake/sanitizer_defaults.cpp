// Compiled into every executable when CONTINUA_SANITIZE=ON.
//
// AddressSanitizer calls this function at start-up to read its default options.
// Leak checking is switched off because Open MPI leaves a few kilobytes
// allocated at exit, part of it from plugins it has already unloaded, and those
// reports cannot be suppressed by name. Out-of-bounds and use-after-free checks
// are not affected. To find PETSc objects that were never destroyed, run the
// program with -malloc_dump: PETSc then lists the unfreed memory and the line
// that allocated it.

extern "C" __attribute__((used, visibility("default"), no_sanitize_address)) const char*
__asan_default_options() {
    return "detect_leaks=0";
}
