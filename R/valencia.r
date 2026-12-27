# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# valencia() ports VALENCIA's nearest-centroid classification (Valencia.py,
# commit 8559d45 of github.com/ravel-lab/VALENCIA; see src/core/valencia.c), and
# ships its reference centroids (data/valencia_centroids.rda, built by
# data-raw/valencia_centroids.r). The reference scores' means and standard
# deviations and the sub-CST colours in VALENCIA_SUBCST below are taken from
# Valencia.py's plot. VALENCIA is under this licence:
#
# MIT License
#
# Copyright (c) 2023 ravel-lab
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.


#' VALENCIA community state types
#'
#' Assigns vaginal microbiome samples to community state types (CSTs) with
#' VALENCIA (France et al. 2020): each sample goes to the most similar of 13
#' reference centroids (sub-CSTs), by Yue and Clayton's (2005) similarity of
#' relative abundances.
#'
#' @param counts  A count table (or relative abundances) whose features are
#'        named as VALENCIA names its taxa (see "Taxon names"). Samples are
#'        rows unless `margin = 2`. A named vector is one sample.
#'
#' @param centroids  The reference centroids: a matrix of relative
#'        abundances, one row per sub-CST (named in the row names) and one
#'        column per taxon (named in the column names). Default:
#'        [valencia_centroids], VALENCIA's 13 published centroids. A data
#'        frame read from VALENCIA's centroids file, whose `sub_CST` column
#'        names the rows, is also accepted.
#'
#' @param totals  Each sample's total read count, by which its counts are
#'        divided, as VALENCIA's `read_count` column: a vector with one value
#'        per sample (matched by name, or else by position), normally at
#'        least the sample's sum (it warns otherwise). Default `NULL` uses
#'        each sample's sum. Give
#'        `totals` when reads were left out of `counts` (such as unclassified
#'        ones) and VALENCIA would have counted them.
#'
#' @param margin  If your samples are in the table's rows, set to `1L`
#'        (the default). If they are in columns, set to `2L`.
#'
#' @param cpus  How many parallel processing threads to use. Results are
#'        the same for any number. Default: all available cores.
#'
#' @details
#' For each sample, the relative abundances \eqn{p} are its counts divided
#' by its total. Its similarity to each centroid \eqn{q} is Yue and
#' Clayton's \eqn{\theta}, over the union of the sample's and the centroid's
#' taxa (a taxon missing from either is 0 there):
#' \deqn{\theta = \frac{\sum p q}{\sum (p - q)^2 + \sum p q}}
#' It is 1 when \eqn{p = q}, and 0 when they share no taxa. Taxa that the
#' centroids don't name still count, through \eqn{\sum p^2}, and lower
#' every similarity. The sample's sub-CST (`type`) is the centroid of
#' largest similarity (the first in the centroids' order, on ties), and its
#' `score` is that similarity. Sub-CSTs are then grouped into CSTs (`cst`):
#' I-A and I-B into I, III-A and III-B into III, and IV-C0 to IV-C4 into
#' IV-C.
#'
#' **The community state types** (France et al. 2020):
#' * **I** (I-A, I-B): dominated by *Lactobacillus crispatus*; almost
#'   entirely in I-A, less so in I-B.
#' * **II**: dominated by *L. gasseri*.
#' * **III** (III-A, III-B): dominated by *L. iners*.
#' * **IV-A**: high to moderate BVAB1 and *Gardnerella vaginalis*.
#' * **IV-B**: high to moderate *G. vaginalis* and *Atopobium vaginae*.
#' * **IV-C**: few *Lactobacillus*, *G. vaginalis* or BVAB1: IV-C0, an even
#'   community with *Prevotella*; IV-C1 to IV-C4, dominated by
#'   *Streptococcus*, *Enterococcus*, *Bifidobacterium* or *Staphylococcus*.
#' * **V**: dominated by *L. jensenii*.
#'
#' **Scores.** VALENCIA's authors compare each sub-CST's scores with those of
#' their reference samples (the means and standard deviations in the
#' `types` attribute, and in `plot(x, "scores")`): a sample scoring far
#' below its sub-CST's reference fits it poorly.
#'
#' @section Taxon names:
#' Features are matched to the centroids' taxa by their exact names, so
#' name them as VALENCIA does (see `colnames(valencia_centroids)`):
#' * species of *Lactobacillus*, *Gardnerella*, *Prevotella*, *Atopobium* and
#'   *Sneathia* as `Genus_species`, such as `"Lactobacillus_crispatus"`,
#'   `"Gardnerella_vaginalis"`;
#' * other taxa summarized to genus, or a higher rank, with a prefix:
#'   `"g_Streptococcus"`, `"f_Enterobacteriaceae"`, `"o_Micrococcales"`;
#' * a few names of their own: `"BVAB1"`, `"BVAB2/BVAB3"`, `"BVAB_TM7"`.
#'
#' Sum features that share a name first (duplicated names are an error).
#' `valencia()` warns when `counts` has none of the taxa that dominate the
#' centroids (*L. crispatus*, *L. iners*, *L. gasseri*, *L. jensenii*,
#' BVAB1, *G. vaginalis*, and the genera *Streptococcus*, *Enterococcus*,
#' *Bifidobacterium* and *Staphylococcus*), since a misnamed one leaves
#' samples in the wrong type; the `matched` column shows how much of each
#' sample was matched. *Prevotella* species are often named differently:
#' VALENCIA's authors suggest merging them all into `"g_Prevotella"`, with
#' centroids merged the same way (`centroids`). VALENCIA's
#' `convert_qiime.py`, which renames QIIME 2 taxonomies, has no equivalent
#' here.
#'
#' @section Differences from Valencia.py:
#' * Valencia.py divides counts by a `read_count` column, which can exceed
#'   the sum of the taxa; `valencia()` divides by each sample's sum unless
#'   `totals` gives the read counts.
#' * A sample of total 0 has `NaN` scores in both, and a type of `NA` here,
#'   with a warning.
#' * A sample that shares no taxa with any centroid scores 0 against all of
#'   them. Valencia.py then assigns it to the first, I-A, with score 0;
#'   `valencia()` does the same, with a warning.
#' * The similarities are computed over each sample's non-zero taxa only,
#'   as \eqn{\sum pq / (\sum p^2 + \sum q^2 - \sum pq)}, which equals
#'   Valencia.py's form to rounding.
#'
#' @return A data frame, a mieco result of kinds `valencia` and `types`
#'   (see [mieco_types]), one row per sample, with columns:
#'   * `sample`: the sample's name.
#'   * `type`: its sub-CST, a factor whose levels are the centroids' names
#'     (`"I-A"` to `"V"`), in the centroids' order.
#'   * `cst`: its CST, a factor (levels `"I"`, `"II"`, `"III"`, `"IV-A"`,
#'     `"IV-B"`, `"IV-C"`, `"V"`).
#'   * `score`: its similarity to its sub-CST's centroid, from 0 to 1.
#'   * `matched`: the proportion of its reads in taxa that the centroids
#'     name.
#'
#'   Its attributes:
#'   * `types`: a data frame, one row per sub-CST, with `type`, `n_samples`,
#'     `top_feature` (the centroid's most abundant taxon), `cst`,
#'     `score_mean` (the mean score of the samples assigned to it), and
#'     `reference_score_mean` and `reference_score_sd`, VALENCIA's mean and
#'     standard deviation of the scores of its reference samples (`NA` for
#'     centroids of other names).
#'   * `profiles`: the centroids, a sub-CSTs \eqn{\times} taxa matrix.
#'   * `scores`: a samples \eqn{\times} sub-CSTs matrix of every
#'     similarity.
#'   * `method`: `"valencia"`.
#'
#'   There is no `selection`: the number of types is fixed by the
#'   centroids. `plot()` draws the centroids' profiles ([plot_bar()]);
#'   [plot_box()] draws the samples' scores by sub-CST, when a sample
#'   has one (see [types_plots]). Its title is "VALENCIA Community State
#'   Types".
#'
#' @section Same names in other packages:
#' None known.
#'
#' @references
#' `r mieco_refs('france2020', 'yue2005', 'ravel2011')`
#'
#' @family community types
#' @seealso [valencia_centroids], [mieco_types], [types_plots]
#' @export
#' @examples
#'     # Read counts of four samples, with VALENCIA's taxon names.
#'     counts <- rbind(
#'       S1 = c(Lactobacillus_crispatus = 9500, Lactobacillus_iners = 300, g_Streptococcus = 200),
#'       S2 = c(Lactobacillus_crispatus = 400, Lactobacillus_iners = 7000, g_Streptococcus = 100),
#'       S3 = c(Lactobacillus_crispatus = 0, Lactobacillus_iners = 50, g_Streptococcus = 9000),
#'       S4 = c(Lactobacillus_crispatus = 3000, Lactobacillus_iners = 3000, g_Streptococcus = 3000) )
#'     counts <- cbind(counts, Gardnerella_vaginalis = c(0, 500, 300, 2000))
#'
#'     # It warns that some of the centroids' key taxa are missing.
#'     vl <- suppressWarnings(valencia(counts))
#'     vl
#'     attr(vl, 'scores')
#'
#'     plot(vl, 'box')
valencia <- function (
    counts, centroids = valencia_centroids, totals = NULL, margin = 1L,
    cpus = n_cpus() ) {
  native_fn('valencia')
}


#' VALENCIA's reference centroids
#'
#' The 13 reference centroids of VALENCIA (France et al. 2020), against which
#' [valencia()] classifies vaginal microbiome samples: the mean relative
#' abundances of 199 taxa in the reference samples of each sub-CST.
#'
#' @format A numeric matrix of 13 sub-CSTs (rows: `"I-A"`, `"I-B"`, `"II"`,
#'   `"III-A"`, `"III-B"`, `"IV-A"`, `"IV-B"`, `"IV-C0"` to `"IV-C4"`, `"V"`)
#'   \eqn{\times} 199 taxa (columns, named as VALENCIA names them; see
#'   [valencia()]). Each row sums to 1, to rounding.
#'
#' @details
#' The centroids were computed from 13,160 taxonomic profiles of 1,975
#' North American women, from 16S rRNA gene amplicon sequencing; only these
#' means are included, no individual data. A revised set of centroids (for
#' instance with all *Prevotella* merged into `"g_Prevotella"`, and the
#' samples' taxa merged the same way) can be given to [valencia()] as its
#' `centroids`.
#'
#' @source `CST_centroids_012920.csv` from VALENCIA, commit 8559d45 of
#'   <https://github.com/ravel-lab/VALENCIA>, built by
#'   `data-raw/valencia_centroids.r` in mieco's source repository.
#'   Released under the MIT licence:
#'
#'   Copyright (c) 2023 ravel-lab
#'
#'   Permission is hereby granted, free of charge, to any person obtaining a
#'   copy of this software and associated documentation files (the
#'   "Software"), to deal in the Software without restriction, including
#'   without limitation the rights to use, copy, modify, merge, publish,
#'   distribute, sublicense, and/or sell copies of the Software, and to
#'   permit persons to whom the Software is furnished to do so, subject to
#'   the following conditions:
#'
#'   The above copyright notice and this permission notice shall be included
#'   in all copies or substantial portions of the Software.
#'
#'   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
#'   OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
#'   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN
#'   NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,
#'   DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
#'   OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE
#'   USE OR OTHER DEALINGS IN THE SOFTWARE.
#'
#' @references
#' `r mieco_refs('france2020')`
#'
#' @seealso [valencia()]
#' @examples
#'     dim(valencia_centroids)
#'     round(valencia_centroids[, 1:5], 3)
"valencia_centroids"


# valencia()'s default `centroids` names the lazy-loaded dataset, which the
# body fetches with getExportedValue() when `centroids` is missing.
utils::globalVariables('valencia_centroids')
