# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Ported from gemelli 0.0.13 (gemelli/ctf.py: ctf(), ctf_helper(),
# ctf_table_processing(), tensals_helper(); gemelli/preprocessing.py:
# build; gemelli/factorization.py: TensorFactorization), which carries this
# notice:
#
#   BSD 3-Clause License
#
#   Copyright (c) 2019, Cameron Martino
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



#' Compositional Tensor Factorization (CTF)
#'
#' Ordinates the **subjects** of a study with repeated measures (time
#' points, or other conditions, of the same subjects): compositional tensor
#' factorization (Martino et al. 2021), as gemelli's `ctf()` and QIIME 2's
#' `gemelli ctf` run it. The samples are arranged in a tensor of subjects
#' \eqn{\times} features \eqn{\times} states, robust-clr transformed, and
#' factorized by a CP (PARAFAC) decomposition that treats zeros and the
#' missing samples as missing values, as [rpca()] does for a table. It
#' separates the differences **between subjects** (a subject ordination,
#' with feature loadings) from the **changes over states** (state loadings,
#' and each subject's trajectory), which an ordination of all the samples
#' confounds.
#'
#' @inheritParams rpca
#'
#' @param counts   A numeric matrix of counts (samples \eqn{\times} features,
#'        or features \eqn{\times} samples with `margin = 2`), or any of the
#'        other objects listed in "Input Types": every sample of every
#'        subject, at every state.
#'
#' @param subjects   Which subject each sample comes from: a vector with one
#'        value per sample, or the name of a column of `data` (gemelli's
#'        `individual_id_column`).
#'        A moxi object with a `subject_key` needs none (**Keys** in
#'        [read_moxi()]).
#'
#' @param states   The state (time point, or other condition) of each sample:
#'        a vector with one value per sample, or the name of a column of
#'        `data` (gemelli's `state_column`). Numbers, text or a factor; their
#'        order (numeric, alphabetical, or the factor's levels) is the order
#'        of the results, but plays no part in the factorization.
#'        A moxi object with a `time_key` needs none (**Keys** in
#'        [read_moxi()]).
#'
#' @param data   A data frame of sample metadata with a row per sample,
#'        matched to the samples by row name (or else in the same order),
#'        when `subjects` or `states` name its columns; or an rbiom or
#'        phyloseq object, whose sample data is used. Samples with a missing
#'        value in `subjects` or `states` are left out (see
#'        [mieco_missing]). Default: `NULL`
#'
#' @param n_axes   The rank of the factorization (gemelli's
#'        `n_components`), which is also the number of axes returned: a
#'        whole number from 1 to 10, and at most the largest of the numbers
#'        of subjects, features and states. Default: `3`
#'
#' @param max_iters   The most iterations of alternating least squares
#'        (gemelli's `max_iterations_als`). Default: `25`
#'
#' @param max_power_iters   The most iterations of the power method from
#'        each random start (gemelli's `max_iterations_rptm`). Default: `25`
#'
#' @param n_starts   The number of random starts of the power method, for
#'        each component (gemelli's `n_initializations`). Default: `25`
#'
#' @param tol   Alternating least squares stops when the relative error of
#'        the model, \eqn{\|T - \mathrm{mask} \odot \hat{T}\| / \|T\|} over
#'        the observed values, is below `tol` (gemelli's `tol_als`). With
#'        real data the error stays well above it, and all `max_iters`
#'        iterations are run. Default: `1e-7`
#'
#' @return A numeric matrix with one row per **subject** and one column per
#'   axis, named `"PC1"`, `"PC2"`, etc. (as gemelli's subject biplot), as
#'   described in "Ordination result" below. Its attributes:
#'
#'   * `method`: `"ctf"`.
#'   * `eig`, `prop`, `trace`: as [rpca()]'s, from the subject ordination:
#'     `eig` is \eqn{s^2 / (n - 1)} for \eqn{n} subjects, and `prop` is
#'     \eqn{s^2 / \sum s^2} over the axes (see "Differences from gemelli").
#'   * `loadings`: One row per feature and one column per axis: the
#'     unit-length feature loadings of the subject biplot.
#'   * `state_loadings`: One row per state and one column per component
#'     of the factorization: the unit-length state factors.
#'   * `trajectories`: A data frame with one row per sample: `sample`,
#'     `subject`, `state`, and one column per component (`PC1`, ...):
#'     the product of the subject's and the state's factors, centred over
#'     the (subject, state) cells that have samples. Each subject's rows
#'     are its trajectory over the states.
#'   * `feature_trajectories`: A data frame with one row per feature and
#'     state: `feature`, `state` and one column per component, the product
#'     of the feature's and the state's factors, centred.
#'   * `dm`: A `dist` object: the Euclidean distances between the samples'
#'     rows of `trajectories` (gemelli's distance matrix).
#'   * `factors`: The CP decomposition itself: a list of `lambda` (the
#'     eigenvalues, decreasing), and the factor matrices `subjects`,
#'     `features` and `states` (one column per component).
#'   * `cost`: The relative error of the model after each iteration of
#'     alternating least squares (see `tol`).
#'   * `n_iters`: The number of iterations run.
#'
#' @details
#'
#' **Method**
#'
#' 1. **Filtering**, as by [rpca()] (including dropping samples with a
#'    single non-zero feature, with a warning).
#' 2. **The tensor.** Samples of the same subject at the same state are
#'    averaged (their counts, after filtering), with a warning. Each sample is robust-clr
#'    transformed (zeros are missing) and becomes the subject's fiber at
#'    its state; subjects without a sample at a state have that fiber
#'    missing. Features are ordered by decreasing total count (ties by
#'    name), and subjects and states by increasing total count of their
#'    samples (ties in their order in the results). These orders only
#'    decide which random numbers each one is given in step 3.
#' 3. **Initialization** by the robust tensor power method (Anandkumar et
#'    al. 2014), as modified by gemelli: for each component, `n_starts`
#'    random starts from numpy's `RandomState(42)` (the Mersenne Twister,
#'    re-seeded for every component, so every component has the same
#'    starts), each refined by `max_power_iters` power iterations, and the
#'    one with the largest eigenvalue kept.
#' 4. **Alternating least squares** over the observed values: each
#'    component in turn, its subject, feature and state factors fitted to
#'    what the other components leave; the state factor is normalized to
#'    unit length and its length is the component's eigenvalue
#'    \eqn{\lambda}. Components are then sorted by decreasing
#'    \eqn{\lambda}.
#' 5. **The subject biplot**: the PCA of \eqn{A\,\mathrm{diag}(\lambda)\,B^T}
#'    (subjects \eqn{\times} features, from the subject factors \eqn{A}
#'    and feature factors \eqn{B}, both centred), as for [rpca()]: scores
#'    \eqn{u\,\mathrm{diag}(s)}, loadings \eqn{v}.
#' 6. **Trajectories** and distances from the factors (see "Value").
#'
#' The biplot's axes are principal axes of the subjects' part of the model,
#' and are not the components of the factorization: `PC1` of the biplot is
#' not `PC1` of `state_loadings` and `trajectories` (gemelli's names, for
#' the components in order of \eqn{\lambda}). The eigenvalues \eqn{\lambda}
#' are all close to 1, because the subject and feature factors carry the
#' components' size; their order says little about the components'
#' importance.
#'
#' `ctf()` takes subjects and states besides the table, so it is called
#' directly rather than through [count_ord()].
#'
#'
#' **Relation to gemelli's results**
#'
#' gemelli reports the subject biplot's singular values \eqn{s} as its
#' "eigenvalues", and the scores divided by them as its subject
#' coordinates: `sweep(ord, 2, sqrt(attr(ord, 'eig') * (n - 1)), '/')`, for
#' \eqn{n} subjects. gemelli's state biplot is `state_loadings` with these
#' feature loadings; its subject and feature trajectories are
#' `trajectories` (named by sample) and `feature_trajectories`.
#'
#'
#' **Speed and memory**
#'
#' The tensor is never formed: every step works from the observed values,
#' because the terms subtracted from the tensor are rank one. The power
#' method shares the random starts among the threads, and the passes of
#' alternating least squares over the observed values are threaded too;
#' results are identical for any `cpus`. `feature_trajectories` has a row
#' for every feature and state, the largest part of the result when there
#' are many states. On 1,000 samples (250 subjects at 4 states, 1,000
#' features with a fifth of their counts non-zero), with the defaults,
#' `ctf()` took 1.9 seconds on one thread, and gemelli 0.0.13 94 seconds
#' (0.25 and 8.8 seconds for 200 samples).
#'
#'
#' **Differences from gemelli**
#'
#' `ctf()` is a port of `gemelli.ctf.ctf()` (gemelli 0.0.13). Its
#' factorization (eigenvalues and factors), trajectories and distances agree
#' with gemelli's to about \eqn{10^{-10}} on the package's test data. Where
#' gemelli is mistaken, `ctf()` corrects it, and its subject biplot then
#' agrees with gemelli's computation with the correction applied:
#'
#' * **Subject and feature labels.** gemelli sorts the rows of the subject
#'   and feature factors by their first column before the biplot, but
#'   labels the result's rows in the original order, so its subject
#'   coordinates and feature loadings are attached to the wrong subjects
#'   and features. `ctf()` keeps the rows in place.
#' * **Eigenvalues paired with the wrong components.** gemelli sorts the
#'   eigenvalues in decreasing order but the factors' columns in increasing
#'   order, and so builds the biplot's matrix with each component's factors
#'   weighted by another's eigenvalue. `ctf()` pairs them.
#' * **Proportion explained.** gemelli gives \eqn{s / \sum s}; `ctf()`
#'   gives \eqn{s^2 / \sum s^2}, the share of the variance, as [rpca()].
#' * **State loadings.** gemelli labels the state factors `PC1`, `PC2`, ...
#'   in increasing order of eigenvalue, the reverse of its trajectories'
#'   order; `ctf()` orders both by decreasing eigenvalue.
#' * **Repeated samples.** For samples of one subject at one state, gemelli
#'   means to average them, but replaces the first one's counts by their
#'   mean truncated to whole numbers, keeps the others in the counts it
#'   orders subjects and states by, and names the cell after the last one.
#'   `ctf()` averages their counts, as if the table had one sample with the
#'   mean counts, and gives each of them the cell's trajectory (so they are
#'   at distance 0).
#' * **Filtering.** gemelli fails (`ValueError`) when its filters remove a
#'   sample; `ctf()` leaves the sample out.
#' * A value is missing exactly when its count is 0 (a robust clr value of
#'   exactly 0 is missing in gemelli), and samples with a single non-zero
#'   feature are dropped with a warning, where gemelli keeps them as missing
#'   samples, as for [rpca()].
#' * gemelli sorts subjects and states with numpy's (unstable) quicksort;
#'   `ctf()` breaks ties in their total counts by their order in the
#'   results. With ties, gemelli's random starts can be given to the subjects
#'   in another order, which changes the results slightly.
#' * With `n_axes = 2`, gemelli adds a third axis of zeros to its outputs
#'   (for its plotting tool); `ctf()` does not.
#' * Biplot axes whose variance is at rounding-error level (when there are
#'   no more subjects or features than axes) are dropped with a warning, as
#'   by [rpca()].
#'
#' What gemelli does and `ctf()` keeps, because it defines the results:
#' the power method deflates each random start by the sum of the current
#' eigenvalues times the start's own outer product (not by the components
#' found so far), and measures each start's eigenvalue against all the
#' components, those not found yet still vectors of ones.
#'
#' @section Sequencing depth:
#' `ctf()` uses the robust clr of [rpca()], so the same caution applies: it
#' is not a correction for uneven sequencing depth, and depth can reach the
#' result through which values are missing. Schloss (2026) found that robust
#' Aitchison PCA "was not insensitive to uneven sequencing effort and did
#' not perform as well as rarefaction" (see also Schloss 2024). See
#' "Sequencing depth" in [rpca()] for a check.
#'
#' @references
#' `r mieco_refs('martino2021', 'anandkumar2014', 'matsumoto1998', 'martino2019a', 'schloss2026', 'schloss2024')`
#'
#' @inheritSection ordination_section Ordination result
#' @inheritSection documentation Input Types
#'
#' @seealso [rpca()], for a table without repeated measures;
#'   [first_differences()], [volatility()] and [nmit()], other methods for
#'   repeated measures; [principal_response_curves()], which follows
#'   treatment groups over time.
#'
#' @export
#' @examples
#'     # 8 subjects in two groups, sampled at 4 time points (one sample
#'     # missing); zeros in the counts.
#'     set.seed(1)
#'     meta <- data.frame(
#'       subject = rep(sprintf('p%d', 1:8), each = 4),
#'       day     = rep(c(0, 7, 14, 28), 8),
#'       group   = rep(c('a', 'b'), each = 16) )
#'     meta <- meta[-6, ]
#'     rownames(meta) <- sprintf('s%02d', seq_len(nrow(meta)))
#'     counts <- matrix(
#'       rpois(nrow(meta) * 20, 30) * rbinom(nrow(meta) * 20, 1, 0.7), nrow(meta), 20,
#'       dimnames = list(rownames(meta), paste0('f', 1:20)) )
#'     b <- meta$group == 'b'
#'     counts[b, 1:3] <- counts[b, 1:3] * (1 + meta$day[b] / 7)
#'
#'     ord <- ctf(counts, 'subject', 'day', meta, cpus = 1)
#'     ord
#'     attr(ord, 'state_loadings')
#'
#'     # The subjects, coloured by group: `data` may have a row per sample.
#'     plot(ord, groups = 'group', data = meta)
#'
#'     # Each subject's trajectory on the first component.
#'     plot(ord, type = 'curve', groups = 'group', data = meta)
#'
#'     # Distances between samples, from their trajectories. The groups are of
#'     # subjects, so whole subjects are permuted (p2, a sample short, stays
#'     # where it is, as a warning says).
#'     permanova(attr(ord, 'dm'), 'group', meta, plots = 'subject', permutations = 99, cpus = 1)
#'
ctf <- function (
    counts,
    subjects,
    states,
    data                  = NULL,
    margin                = 1L,
    n_axes                = 3L,
    max_iters             = 25L,
    max_power_iters       = 25L,
    n_starts              = 25L,
    tol                   = 1e-7,
    min_sample_count      = 0,
    min_feature_count     = 0,
    min_feature_frequency = 0,
    cpus                  = n_cpus() ) {
  native_fn('ctf')
}



# ctf()'s state loadings as a data frame: `state` (as given: a number
# stays a number) and one column per component.
ctf_state_frame <- function (x) {
  sl <- attr(x, 'state_loadings', exact = TRUE)
  df <- id_frame(sl, 'state')
  ft <- attr(x, 'feature_trajectories', exact = TRUE)
  st <- if (is.data.frame(ft)) unique(ft$state)
  if (length(st) == nrow(df)) df$state <- st
  df
}
