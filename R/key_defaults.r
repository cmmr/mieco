# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Defaults from What a moxi File Says of Its Samples
#'
#' A moxi file can say which columns of its metadata hold the subject, the time and
#' the processing batch of each sample, and which samples are negative controls.
#' mieco's functions can take these in place of arguments that aren't given. **They do
#' so only when it is turned on.** Off, the default, a call does what its arguments
#' say, whatever kind of object the data is.
#'
#' @details
#'
#' **Turning it on**
#'
#' | Where | How |
#' | :---- | :-- |
#' | R | `options(mieco.key_defaults = TRUE)` |
#' | Python | `mieco.options.key_defaults = True` |
#' | The command line | `--key-defaults` (`--key-defaults false`: off) |
#' | All of them | the environment variable `MIECO_KEY_DEFAULTS`: `1` or `true`; `0`, `false`, empty or unset is off |
#'
#' The environment variable counts where the setting of R, of Python or of the command
#' isn't there; `options(mieco.key_defaults = FALSE)` is off in any case.
#'
#' **What stands for what**
#'
#' The file, or the samples' axis, names the columns by its attributes
#' `subject_key`, `time_key` and `batch_key` (the samples' own go first, and `NA` there
#' says that the samples have none), whatever they are called. A
#' column `samp_category` in MIxS's words says which samples are negative
#' controls, when it says `"negative control"` of one. The object is the one given as
#' `data`, or else as `counts`.
#'
#' | Argument | Is the file's | Of |
#' | :------- | :------------ | :- |
#' | `subjects` | `subject_key` | [ctf()], [feature_volatility()], [first_differences()], [first_distances()], [nmit()], [subject_summary()], [volatility()]; [alpha_ttest()], [alpha_wilcoxon()], [da_ttest()] and [da_wilcoxon()], which are then paired tests; [dysbiosis_score()] and [rademu()] |
#' | `plots` | `subject_key` | [permanova()] and [principal_response_curves()], which then permute whole subjects |
#' | `states`, `time` | `time_key` | [ctf()], [feature_volatility()], [first_differences()], [first_distances()], [principal_response_curves()], [volatility()], and [subject_summary()] for a `measure` over time |
#' | `batch` | `batch_key` | [batch_correct()], [combat()], [combat_seq()], [conqur()], [conqur_tune()], [mmuphin()] and [percentile_norm()]; and [decontam()], which then tests each batch on its own |
#' | `neg` | `samp_category` | [decontam()], [decontam_not()], [plot_frequency()] |
#'
#' [alpha_test()], [da_test()], [dist_test()] and [da_sensitivity()] do so for the methods
#' that they run, and [mieco_check()] and [mieco_resolve()] as the functions do.
#'
#' **What is said of it**
#'
#' * Every such call says in one line what it took, a message of class `mieco_keys`
#'   (see [mieco_conditions]): `subjects: column 'patient' (the file's subject_key),
#'   so the test is paired: give NULL for an unpaired one.`
#' * The result's history has the columns as if they had been named, and in the step's
#'   `keys` the key that each came from (see [mieco]); the result says it when it is
#'   printed, and [methods_text()] names the columns.
#' * Off, only the error of an argument that a function can't do without mentions the
#'   key that would have answered it.
#'
#' **An argument that is given is used in any case, `NULL` too**: `da_wilcoxon(x, 'arm',
#' subjects = NULL)` is unpaired. On the command line that is `--null subjects`.
#'
#' **What is never taken from a file**
#'
#' * `subjects` and `plots` when `strata`, or a matrix of `permutations`, is given: the
#'   caller has said how the samples belong together.
#' * `strata`, the blocks to permute or to compare within. Whether subjects are the
#'   right ones depends on what is tested: for what is the same in all of a subject's
#'   samples they leave nothing to permute.
#' * The terms of a formula, such as `(1 | patient)`.
#' * `trend` of [alpha_lm()], [da_lm()] and `gradient` of [titan()]: they ask a question about a
#'   variable, which need not be time.
#'
#' `mieco convert --keys subject=patient time=day batch=run` ([mieco_cli()]) writes a file that
#' says so, as does the \pkg{moxi} package.
#'
#' @name mieco_key_defaults
#' @aliases mieco.key_defaults MIECO_KEY_DEFAULTS
#' @seealso [read_moxi()]
#' @examples
#'     # A file that says whose each sample is, in its column `patient`.
#'     counts <- matrix(c(12, 3, 0, 7, 5, 9, 2, 1, 4, 14, 6, 8), 6)
#'     dimnames(counts) <- list(paste0('S', 1:6), c('A', 'B'))
#'     meta   <- data.frame(patient = rep(c('p1', 'p2', 'p3'), 2), arm = rep(c('x', 'y'), each = 3))
#'     rownames(meta) <- rownames(counts)
#'     dir    <- tempfile()
#'     dir.create(dir)
#'     table  <- file.path(dir, 'counts.tsv')
#'     data   <- file.path(dir, 'samples.tsv')
#'     file   <- file.path(dir, 'study.moxi')
#'     write.table(t(counts), table, sep = '\t', quote = FALSE, col.names = NA)
#'     write.table(meta,   data,  sep = '\t', quote = FALSE, col.names = NA)
#'
#'     # mieco convert --counts counts.tsv --data samples.tsv --keys subject=patient \
#'     #   --out study.moxi
#'     mieco_cli(c('convert', '--counts', table, '--data', data,
#'                 '--keys', 'subject=patient', '--out', file))
#'     x <- read_moxi(file)
#'
#'     # Off: an unpaired test. On: a paired one, which it says.
#'     da_ttest(x, 'arm')
#'     old <- options(mieco.key_defaults = TRUE)
#'     da_ttest(x, 'arm')
#'     da_ttest(x, 'arm', subjects = NULL)
#'     options(old)
#'     unlink(dir, recursive = TRUE)
NULL


# The setting of this session, for the core: TRUE, FALSE, or NULL for none (then the core
# reads the environment variable). A command's own flag goes before the option.
key_defaults <- function () {
  v <- CLI$key_defaults %||% getOption('mieco.key_defaults')
  if (is.null(v)) return (NULL)
  if (!is.logical(v) || length(v) != 1L || is.na(v)) stop_input('The option `mieco.key_defaults` must be TRUE or FALSE.')
  v
}
