# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# qmp_rarefy() ports the steps of rarefy_even_sampling_depth() in QMP.R
# (https://github.com/raeslab/QMP), which is:
#
#   BSD 3-Clause License
#
#   Copyright (c) 2017, Raes Lab
#   All rights reserved.
#
#   Redistribution and use in source and binary forms, with or without
#   modification, are permitted provided that the following conditions are met:
#
#   * Redistributions of source code must retain the above copyright notice, this
#     list of conditions and the following disclaimer.
#
#   * Redistributions in binary form must reproduce the above copyright notice,
#     this list of conditions and the following disclaimer in the documentation
#     and/or other materials provided with the distribution.
#
#   * Neither the name of the copyright holder nor the names of its
#     contributors may be used to endorse or promote products derived from
#     this software without specific prior written permission.
#
#   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
#   AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
#   IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
#   DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
#   FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
#   DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
#   SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
#   CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
#   OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
#   OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
# Modified port: the script's steps (sampling depths, the minimum, each
# sample's target, rarefying, scaling by the rarefied total and the load) are
# kept; ceiling() is not applied (counts must be integers), targets are
# floored with a tolerance for rounding, mieco's rarefy() C code replaces
# phyloseq::rarefy_even_depth(), and any table class is accepted. See
# plans/qmp.md.



#' Quantitative Microbiome Profiling: Absolute Abundances from a Measured Load
#'
#' Turn relative abundances into estimates of absolute abundance, using each
#' sample's measured total microbial **load** (flow cytometry cell counts,
#' total 16S qPCR, a spike-in, DNA yield, ...).
#'
#' * `qmp_scale()`: "relative abundance \eqn{\times} load" (Jian et al.
#'   2020; most qPCR and spike-in studies). Each sample's counts are divided
#'   by its total and multiplied by its load:
#'   \deqn{q_{ij} = x_{ij} / n_i \times L_i}
#' * `qmp_rarefy()`: quantitative microbiome profiling as published by
#'   Vandeputte et al. (2017). Each sample is first rarefied to the **same
#'   sampling depth relative to its load** (reads per cell), so that every
#'   sample has the same detection limit in absolute units, then scaled to
#'   its load. The steps follow the authors' script, `QMP.R`:
#'   1. Each sample's sampling depth is \eqn{s_i = n_i / L_i}, its total
#'      number of reads over its load.
#'   2. \eqn{s_{min} = \min_i s_i}.
#'   3. Sample \eqn{i} is rarefied, without replacement, to
#'      \eqn{t_i = \lfloor s_{min} L_i \rfloor} reads (so \eqn{t_i \le n_i};
#'      the sample with the smallest \eqn{s_i} keeps all its reads).
#'   4. The rarefied counts \eqn{r_{ij}} are scaled to the load:
#'      \eqn{q_{ij} = r_{ij} / t_i \times L_i}.
#'
#' @inheritParams documentation
#'
#' @param counts  A count table (samples \eqn{\times} features); see
#'        **Input Types**. `qmp_rarefy()` needs whole numbers (integer
#'        counts).
#'
#' @param load  The total microbial load of each sample, in any absolute
#'        unit (cells per gram, 16S copies per µl, ...): finite and greater
#'        than 0. A numeric vector with one value per sample, matched to the
#'        samples by name when both are named, else in the samples' order.
#'        Or, when `data` is given, the name of one of its columns (or a
#'        vector with one value per row of `data`).
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, holding `load` as a column. Rows are matched to the samples
#'        in `counts` by row name, and rows for other samples are ignored;
#'        without row names, they must be in the same order as the samples.
#'        Default: `NULL`.
#'        A missing value (`NA`) in a variable the call uses is an error, not
#'        left out: see [mieco_missing].
#'
#' @param seed  An integer seed for the random rarefaction. The same seed
#'        gives the same result, for any `cpus`. Default: `0`.
#'
#' @return A table of absolute abundances (doubles), in the form of `counts`,
#'   as [normalize()] returns it: the same orientation (an object's: samples in rows) and dimnames, a base
#'   `matrix` for a base `matrix`, the same \pkg{Matrix} class (`dgCMatrix`,
#'   `dgTMatrix`, `dgeMatrix`) or a \pkg{slam} `simple_triplet_matrix` for
#'   those, with zeros not stored; and a `phyloseq`, `rbiom`,
#'   `SummarizedExperiment` or `moxi` object gives its count matrix. Each sample's
#'   values sum to its `load`.
#'
#'   `qmp_rarefy()`'s result also has attributes `sampling_depth` (each
#'   sample's \eqn{s_i}) and `target` (its \eqn{t_i}, the number of reads
#'   it was rarefied to), named by sample. They are attached to every class,
#'   sparse ones too, but subsetting or converting a \pkg{Matrix} or
#'   \pkg{slam} object drops them, so read them first.
#'
#'   The result records `"qmp"` in `attr(x, ".mieco")$norm` (`qmp_rarefy()`:
#'   `"rarefy"`, then `"qmp"`), after what `counts` recorded: see
#'   [mieco_norm]. A base `matrix` result has the class `c("mieco",
#'   "matrix", "array")`, and prints as a plain matrix.
#'
#' @section Before and after:
#'
#' * **Neither method makes the data less noisy.** The error of the load
#'   measurement carries straight into every taxon (Vandeputte et al. 2017;
#'   Props et al. 2017): measure load in replicate.
#' * **16S copy-number correction** (dividing each taxon's counts by its 16S
#'   gene copy number) is a separate, earlier step in Vandeputte's pipeline,
#'   and isn't part of either function. Do it with `sweep()` (see the
#'   examples). The authors' script then rounds the corrected table **up**
#'   with `ceiling()`; `qmp_rarefy()` requires whole numbers instead, so call
#'   `qmp_rarefy(ceiling(x), load)` to do as the script does.
#' * **Spike-ins:** the load is usually
#'   `spike_added * total_reads / spike_reads`. Drop the spike-in feature
#'   from `counts` before calling `qmp_*()`.
#' * **The results are absolute abundances, not compositions.** Don't follow
#'   them with a centred log ratio (`norm = 'clr'`), which removes the load
#'   again. Bray-Curtis on QMP data is the usual next step: [bray()] or
#'   [beta_div()] with `norm = 'none'`.
#'
#' @section Predicted loads:
#'
#' Without a measured load, one can be predicted from a fecal profile with
#' the MLP tool of Nishijima et al. (2025;
#' \url{https://microbiome-tools.embl.de/mlp/}; an R package not on CRAN):
#' `pred <- MLP(profile, profiler, training_data, "load")` gives cells per
#' gram, to pass as `load`: `qmp_scale(counts, pred$load)`, with `counts`'
#' samples in the same order as `profile`'s. MLP's own `"qmp"` output is
#' the same calculation as `qmp_scale()`. But:
#'
#' * **A prediction is not a measurement.** It is computed from the same
#'   relative profile, so it adds no independent information, its errors
#'   are tied to composition, and it can't confirm a compositional result
#'   (mieco's reasoning). Predicted and measured loads correlated at
#'   \eqn{r \approx} 0.67–0.68 within, and 0.56 across, the training
#'   cohorts.
#' * **Human stool only**, profiled with the supported tools (mOTUs,
#'   MetaPhlAn, DADA2 + RDP), and trained on European cohorts.
#' * That load is "the major determinant of gut microbiome variation" is a
#'   reason to measure or adjust for load, not a validation of any one
#'   prediction.
#'
#' @section Differences from QMP.R:
#'
#' `qmp_rarefy()` follows `rarefy_even_sampling_depth()` in the authors'
#' `QMP.R` (BSD-3, © 2017 Raes Lab), except:
#'
#' * It doesn't apply `ceiling()` to `counts`; non-integer counts are an
#'   error.
#' * Targets \eqn{s_{min} L_i} are floored (as the script's call to
#'   `phyloseq::rarefy_even_depth()` does), but a value within
#'   \eqn{10^{-9}} (relative) of a whole number counts as that number, so
#'   that floating-point rounding never costs a read; the sample with the
#'   smallest sampling depth keeps all its reads.
#' * A sample whose target is 0 reads (a load so small that
#'   \eqn{s_{min} L_i < 1}) is an error, naming it, where the script returns
#'   `NaN`s. So is an empty sample.
#' * Rarefaction uses mieco's own [rarefy()] code and `seed`, so the
#'   random draws differ from the script's (`rngseed = 711`), while the
#'   sampling depths, targets, and totals are the same.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' `r mieco_refs('vandeputte2017', 'jian2020', 'nishijima2025', 'props2017')`
#'
#' @seealso [normalize()], [rarefy()], and the compositional methods, which
#'   recover only ratios when no load was measured: [alr()], [log_ratio()],
#'   [rho_p()], [replace_zeros()].
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @name qmp
#' @export
#' @examples
#'     # Cell counts per gram for each sample of ex_counts.
#'     load <- c(Saliva = 2.0e10, Gums = 4.1e10, Nose = 1.0e10, Stool = 3.2e10)
#'
#'     # Relative abundance x load
#'     q <- qmp_scale(ex_counts, load)
#'     q[1:3, 1:3]
#'     all.equal(rowSums(q), load)
#'
#'     # Vandeputte et al.'s QMP: rarefy to an even sampling depth first
#'     q <- qmp_rarefy(ex_counts, load)
#'     q[1:3, 1:3]
#'     attr(q, 'sampling_depth')[1:3]  # reads per cell
#'     attr(q, 'target')[1:3]          # reads kept
#'
#'     # The load as a column of sample metadata
#'     meta <- data.frame(cells = load, row.names = names(load))
#'     q <- qmp_scale(ex_counts, 'cells', data = meta)
#'
#'     # 16S copy-number correction comes first, as in the authors' script
#'     copies <- seq(1, 4, length.out = ncol(ex_counts))  # per taxon
#'     x <- sweep(ex_counts, 2, copies, '/')
#'     q <- qmp_rarefy(ceiling(x), load)
#'
#'     # Usually followed by Bray-Curtis distances
#'     dm <- bray(qmp_rarefy(ex_counts, load))
#'
qmp_scale <- function (
    counts, load, data = NULL, margin = 1L, cpus = n_cpus() ) {
  native_fn('qmp_scale')
}


#' @rdname qmp
#' @export
qmp_rarefy <- function (
    counts, load, data = NULL, margin = 1L, seed = 0L, cpus = n_cpus() ) {
  native_fn('qmp_rarefy')
}


# Each sample's total, for a validated count table.
sample_totals <- function (counts, margin) {
  as.vector(switch(
    get_matrix_package(counts),
    base   = if (margin == 1L) rowSums(counts) else colSums(counts),
    slam   = if (margin == 1L) slam::row_sums(counts) else slam::col_sums(counts),
    Matrix = if (margin == 1L) Matrix::rowSums(counts) else Matrix::colSums(counts) ))
}
