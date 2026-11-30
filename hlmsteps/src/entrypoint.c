// Registers the compiled routines. Built with the Rust core (extendr) unless
// the package was configured without a Rust toolchain (or with HLMSTEPS_NO_RUST
// set), in which case nothing is registered and every computation uses the
// package's pure-R code.
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

#ifdef HLMSTEPS_NO_RUST
void R_init_hlmsteps(DllInfo *dll) {
  R_registerRoutines(dll, NULL, NULL, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
#else
void R_init_hlmsteps_extendr(void *dll);
void register_extendr_panic_hook(void);
void R_init_hlmsteps(DllInfo *dll) {
  register_extendr_panic_hook();
  R_init_hlmsteps_extendr(dll);
}
#endif
