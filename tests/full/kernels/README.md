# What the tests need to reach a kernel

mieco's functions run in the C core, by name (plans/core_call.md, "R functions as calls
of the native ones"). These files are the R code that was between the arguments and the
kernels (`src/core/*.c`, by `src/r_*.c`), as far as a test still needs it: to give a
kernel what its reference drew or chose (the null models' own tables, permutations,
folds, starts, dispersions, a generator's stream), or to read what the functions don't
return. That a kernel gives a reference's numbers from the reference's draws is the
evidence that the method is right, and no exported function takes them.

- `helper.r` sources every file here. The functions see the package's own, exported or
  not, as the tests do.
- Each file is called as the one of `R/` that it came from (at ee46c41, with its history).
- Nothing in the package uses them, and none is a place for new code. When a function here
  is all that calls an entry of `src/init.c`, that entry is the tests' too.
- What replaces them, one at a time: a name of the core's that begins with a dot and takes
  the draws, as `.factor` and `.na_rule` do (`src/core/frame_test.c`).
