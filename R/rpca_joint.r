# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Ported from gemelli 0.0.13 (gemelli/rpca.py: joint_rpca(),
# rpca_with_cv()), which carries this notice:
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



#' Joint Robust Aitchison PCA (Joint-RPCA) of Several Tables
#'
#' Ordinates the same samples measured by several 'omics at once (16S,
#' metagenomics, metabolomics, ...): Joint-RPCA (Cordazzo Vargas et al.
#' 2026), as gemelli's `joint_rpca()` and QIIME 2's `gemelli joint-rpca`
#' run it. Each table is robust-clr transformed, and one low-rank model
#' with **shared sample factors** and a feature factor per table is fitted
#' to all of them, treating zeros as missing values, as [rpca()] does for
#' one table. Held-out test samples give a cross-validated reconstruction
#' error after each iteration, to guide the choice of `n_axes`; they are
#' then projected onto the ordination. With one table, it is gemelli's
#' `rpca_with_cv()`.
#'
#' @inheritParams rpca
#'
#' @param counts   A list of two or more count tables (one is allowed) of
#'        the same samples, each a numeric matrix (samples \eqn{\times}
#'        features) or any of the other objects listed in "Input Types",
#'        named by table: `list(taxa = otus, metabolites = mtb)`. Unnamed
#'        tables are called `"table1"`, `"table2"`, etc. Samples are matched
#'        by name; only those in every table are used (see "Method"). Without
#'        sample names in any table, the tables must have the same samples in
#'        the same order. Feature names must be unique across the tables
#'        (see `shared_names`); a table
#'        without feature names has them made from its name: `"taxa:1"`,
#'        `"taxa:2"`, etc.
#'
#' @param margin   The orientation of every table: `1` if samples are rows,
#'        `2` if samples are columns. Ignored for rbiom and phyloseq objects,
#'        which know their own. Default: `1`
#'
#' @param n_axes   The rank of the joint model, which is also the number of
#'        axes returned: a whole number from 1 to 10. Reduced, with a
#'        warning, to one less than the number of training samples or of
#'        features in the smallest table. Default: `3`
#'
#' @param max_iters   The number of iterations: they are all run (there is no
#'        tolerance, as in gemelli). Default: `5`
#'
#' @param n_test_samples   How many samples to hold out as test samples when
#'        `test_samples` is `NULL`, chosen spread along the first axis of an
#'        [rpca()] of the first table (see "Test samples"); `0` for none.
#'        Must be less than the number of samples used. Default: `10`
#'
#' @param test_samples   The test samples, instead of choosing them: the
#'        names of samples, a logical vector with one value per sample used
#'        (`TRUE` for a test sample), or the name of a column of `data`
#'        holding `"train"` or `"test"` for each sample (gemelli's
#'        `train_test_column`). Default: `NULL`, to choose
#'        `n_test_samples` of them.
#'
#' @param data   A data frame of sample metadata, with a row per sample
#'        (matched by row name, else in the first table's order), when
#'        `test_samples` names one of its columns. Default: `NULL`
#'
#' @param norm   `"rclr"`, the robust clr transform of each table (gemelli's
#'        default), or `"none"` for tables already transformed (or
#'        normalized): their values are used as they are, with `NA` as the
#'        missing values, and the filters are not applied (as gemelli's
#'        `rclr_transform_tables = False`). Default: `"rclr"`
#'
#' @param min_sample_count,min_feature_count,min_feature_frequency   [rpca()]'s
#'        filters, applied to each table. Default: `0`
#'
#' @param shared_names   What to do with feature names that more than one
#'        table has (a genus in a 16S and in a metagenomic table):
#'        `"error"` (the default) stops, naming them; `"suffix"` adds the
#'        table's name to each of them, in every table that has it
#'        (`"Prevotella:taxa"` and `"Prevotella:genes"`). The features stay
#'        apart in the model either way.
#'
#' @param distances   If `TRUE`, also return gemelli's distances between
#'        samples, as a `dist` object in attribute `dm`. See "Distances"
#'        below. Default: `FALSE`
#'
#' @return A numeric matrix with one row per sample used (the training and
#'   the test samples, in the first table's order) and one column per axis,
#'   named `"RPCA1"`, `"RPCA2"`, etc., as described in "Ordination result"
#'   below. Its attributes are those of [rpca()] (`method`, `eig`, `prop`,
#'   `trace`, `loadings`, `n_iters`, and `dm` with `distances = TRUE`) except
#'   `cost`, and:
#'
#'   * `method`: `"rpca_joint"`.
#'   * `eig`, `prop`, `trace`: as [rpca()]'s, from the training samples:
#'     `eig` is \eqn{s^2 / (n - 1)} for \eqn{n} training samples.
#'   * `loadings`: One row per feature of every table (stacked, in the order
#'     of `counts`) and one column per axis: the unit-length feature
#'     loadings. Its attribute `table` is a factor naming each row's table,
#'     so `split(as.data.frame(attr(ord, "loadings")), attr(attr(ord,
#'     "loadings"), "table"))` gives each table's.
#'   * `test`: A logical vector, `TRUE` for the rows of the test samples.
#'   * `cv_error`: A data frame with one row per iteration: `iteration`,
#'     `mean` and `sd`, the mean and (population) standard deviation over
#'     the tables of the test samples' reconstruction error (gemelli's
#'     `mean_CV` and `std_CV`). `NA` without test samples.
#'
#' @details
#'
#' **Method**
#'
#' 1. **Filtering and samples.** Each table is filtered as by [rpca()]
#'    (including dropping samples with a single non-zero feature, with a
#'    warning); samples that are not in every table are dropped, with a
#'    warning; the tables, cut to the shared samples, are filtered again,
#'    and the samples still in every table are used. With `norm = "none"`
#'    there is no filtering.
#'
#' 2. **Robust clr** of each table, as by [rpca()]: zeros are missing.
#'
#' 3. **Test samples** are held out (see "Test samples").
#'
#' 4. **Joint matrix completion.** The training samples' tables, side by
#'    side, start the model as [rpca()]'s OptSpace does: their top
#'    `n_axes` singular vectors, and the matrix \eqn{S} fitted to the
#'    observed values. Each iteration takes, for each table, one gradient
#'    step and line search from the shared sample factor \eqn{U}, that
#'    table's feature factor \eqn{V_t} and \eqn{S}, giving the table's own
#'    \eqn{U_t} and a new \eqn{V_t}; \eqn{S_t} is fitted to the table, and
#'    the test samples' reconstruction error measured with it. Then \eqn{U}
#'    becomes the mean of the \eqn{U_t}, and \eqn{S} the diagonal of the top
#'    `n_axes` eigenvalues of the mean of \eqn{U_t U_t^T}, normalized to
#'    unit length, which also rescales each \eqn{V_t}.
#'
#' 5. **PCA.** The completed matrix \eqn{X = U S [V_1; \dots; V_T]^T} is
#'    centered (columns, then rows) and decomposed as for [rpca()]: the
#'    training samples' scores are \eqn{u\,\mathrm{diag}(s)}, the feature
#'    loadings \eqn{v}.
#'
#' 6. **Projection** of the test samples: their robust clr values over all
#'    the tables, centered by rows and then by columns over the observed
#'    values (zeros stay missing), times \eqn{v}, divided by
#'    \eqn{\|s\|}, the norm of all the singular values together (as
#'    gemelli's `transform()`), and multiplied by each axis's \eqn{s} as the
#'    training samples' scores are. As in gemelli, the two sets are **not
#'    on the same scale**: the training samples' coordinates come from the
#'    model, whose overall size is not the data's (gemelli normalizes
#'    \eqn{S} at every iteration, and \eqn{V_t} shrinks with it), and the
#'    test samples' from their data, divided by \eqn{\|s\|} rather than
#'    by each axis's \eqn{s}. Compare test samples with each other, and
#'    read their side of each axis, but not their distance from the
#'    training samples.
#'
#' `rpca_joint()` takes several tables, so it is called directly rather
#' than through [count_ord()].
#'
#'
#' **Test samples**
#'
#' The cross-validation error is the root mean squared difference, over the
#' test samples' observed values, between their centered robust clr values
#' and their reconstruction from the model after each iteration; its mean
#' over the tables is the curve that `plot(ord, type = "curve")` draws. It
#' shows whether the model fits data it has not seen better with more
#' iterations, and comparing it across values of `n_axes` is gemelli's way
#' of choosing the rank.
#'
#' With `test_samples = NULL`, `n_test_samples` test samples are chosen as
#' gemelli chooses them: an [rpca()] of the first table (its defaults, with
#' `n_axes`), its samples sorted by their scores on the first axis, and the
#' samples at evenly spaced positions in that order (`round(seq(0, n - 1,
#' length.out = n_test_samples))`, counting from 0, rounding half to even),
#' so that they span that axis. gemelli sorts by the sign its SVD happens to
#' give the axis, where mieco makes the largest score positive; when a
#' position falls exactly halfway between two samples (as with 10 samples
#' and 3 test samples: 0, 4.5, 9), reversing the order picks the other one,
#' so gemelli may then hold out a neighbour of mieco's choice.
#'
#' Give `test_samples` to choose them yourself, e.g. at random:
#'
#' ```r
#' ord <- rpca_joint(list(taxa = otus, metabolites = mtb),
#'                   test_samples = sample(rownames(otus), 10))
#' ```
#'
#'
#' **Distances**
#'
#' With `distances = TRUE`, `rpca_joint()` also returns gemelli's distances:
#' Euclidean distances between the samples' rows of gemelli's sample
#' loadings, the scores divided by each axis's singular value
#' (\eqn{u}), with the projected test samples in gemelli's units (before
#' they are multiplied by \eqn{s}). So, unlike those of [rpca()], they are
#' between the PCA's sample loadings, not OptSpace's factor \eqn{U}, and
#' they include the test samples, on their own scale (see "Method"). All
#' `n_axes` axes count equally in them.
#'
#'
#' **Relation to gemelli's results**
#'
#' As for [rpca()]: gemelli reports the singular values \eqn{s} as its
#' "eigenvalues", and the scores divided by them as its sample loadings, for
#' the test samples too: `sweep(ord, 2, sqrt(attr(ord, 'eig') * (n - 1)),
#' '/')`, with \eqn{n} the number of training samples, is gemelli's
#' `samples`. gemelli numbers the iterations of its cross-validation table
#' from 0; `cv_error` numbers them from 1.
#'
#'
#' **Speed and memory**
#'
#' As for [rpca()]: nothing of size samples \eqn{\times} features is formed;
#' every pass over the observed values is threaded, and results are
#' identical for any `cpus`. The shared factor's eigenvalues, those of an
#' \eqn{n \times n} matrix in gemelli, come from a \eqn{kT \times kT} one
#' for \eqn{T} tables. Each iteration costs about one [rpca()] iteration
#' per table. On two tables of 1,000 samples (1,000 taxa with a fifth of
#' their counts non-zero, and 300 metabolites), with the defaults,
#' `rpca_joint()` took 0.6 seconds on one thread, and gemelli 0.0.13 9
#' seconds (0.06 and 1.2 seconds for 200 samples).
#'
#'
#' **Differences from gemelli**
#'
#' `rpca_joint()` is a port of `gemelli.rpca.joint_rpca()` (gemelli 0.0.13).
#' On the package's test tables, with the same test samples, results agree
#' with gemelli's to about \eqn{10^{-10}} (relative), with these exceptions:
#'
#' * As for [rpca()]: a value is missing exactly when its count is 0 (with
#'   `norm = "none"`, when it is `NA`), where gemelli's OptSpace also treats
#'   any value that is exactly 0 as missing, in the training samples (but
#'   not the test samples); and samples with a single non-zero feature in a
#'   table are dropped with a warning, where gemelli keeps them.
#' * gemelli requires \eqn{2 \le k \le \min(n, m) - 1} for every table;
#'   `rpca_joint()` accepts `n_axes = 1` and reduces `n_axes` with a
#'   warning.
#' * gemelli's own training samples are in the order of a Python set, which
#'   changes from run to run; here they are in the first table's order.
#'   Results do not depend on the order, apart from rounding.
#' * Axes whose variance is at rounding-error level are dropped with a
#'   warning, as by [rpca()].
#' * gemelli's test-sample rule is followed with the sign of [rpca()]'s
#'   first axis (see "Test samples").
#' * `test_samples` given as a column of `data` must hold only `"train"`
#'   and `"test"`; gemelli leaves samples with any other value out of both.
#'
#' @section Sequencing depth:
#' `rpca_joint()` uses the robust clr of [rpca()], so the same caution
#' applies: it is not a correction for uneven sequencing depth, and depth
#' can reach the result through which values are missing. Schloss (2026)
#' found that robust Aitchison PCA "was not insensitive to uneven
#' sequencing effort and did not perform as well as rarefaction" (see also
#' Schloss 2024). See "Sequencing depth" in [rpca()] for a check, done
#' table by table.
#'
#' @references
#' `r mieco_refs('cordazzovargas2026', 'martino2019a', 'keshavan2010', 'schloss2026', 'schloss2024')`
#'
#' @inheritSection ordination_section Ordination result
#' @inheritSection documentation Input Types
#'
#' @seealso [rpca()], for one table; [coinertia()], the classical
#'   co-inertia analysis of two tables of the same samples, with the RV
#'   coefficient and its test; [procrustes()] and [procrustes_test()],
#'   which compare ordinations of two tables of the same samples;
#'   [diablo()], which integrates tables to separate known groups.
#'
#' @export
#' @examples
#'     # Two tables measured on the same 30 samples, of two kinds; zeros
#'     # in the taxa.
#'     set.seed(1)
#'     grp  <- rep(c('a', 'b'), each = 15)
#'     taxa <- matrix(rpois(30 * 25, 20) * rbinom(30 * 25, 1, 0.7), 30, 25,
#'                    dimnames = list(paste0('s', 1:30), paste0('taxon', 1:25)))
#'     taxa[grp == 'b', 1:3] <- taxa[grp == 'b', 1:3] * 5
#'     mtb  <- matrix(rpois(30 * 15, 50), 30, 15,
#'                    dimnames = list(paste0('s', 1:30), paste0('m', 1:15)))
#'     mtb[grp == 'b', 1:2] <- mtb[grp == 'b', 1:2] * 3
#'
#'     ord <- rpca_joint(list(taxa = taxa, metabolites = mtb), n_axes = 2,
#'                       n_test_samples = 5, cpus = 1)
#'     ord
#'     attr(ord, 'cv_error')
#'     plot(ord, groups = grp)
#'     plot(ord, type = 'curve')
#'
#'     # The loadings of each table.
#'     ld <- as.data.frame(ord, part = 'loadings')
#'     head(ld[ld$table == 'metabolites', ])
#'
rpca_joint <- function (
    counts,
    margin                = 1L,
    n_axes                = 3L,
    max_iters             = 5L,
    n_test_samples        = 10L,
    test_samples          = NULL,
    data                  = NULL,
    norm                  = 'rclr',
    min_sample_count      = 0,
    min_feature_count     = 0,
    min_feature_frequency = 0,
    shared_names          = 'error',
    distances             = FALSE,
    cpus                  = n_cpus() ) {
  native_fn('rpca_joint')
}
