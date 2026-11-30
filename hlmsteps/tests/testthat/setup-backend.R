# HLMSTEPS_BACKEND=r runs the whole test suite on the pure-R code (the default is
# the compiled Rust core when the package has it)
if (nzchar(Sys.getenv("HLMSTEPS_BACKEND"))) options(hlmsteps.backend = Sys.getenv("HLMSTEPS_BACKEND"))
