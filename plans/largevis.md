# `largevis()`: LargeVis

**Priority:** 124 (last). **Tier:** port from uwot's C++ headers (BSD-2).
**Superseded** by UMAP. Read [README.md](README.md) first.


## Decisions (2026-12-21)

These settle every "ask the user" in this plan; where the text below
still says to ask, this section wins.

- Owner, 2026-12-21: build it, although superseded by UMAP; the docs say so.


## Decisions made while implementing (2026-12-23)

Implementation: `R/largevis.r`; `C_largevis_sgd()` and `sgd_layout()` in
`src/umap.c`; `C_tsne_p()` in `src/tsne.c`. Read of uwot: only its BSD-2
headers and `lvish()`'s help page. How `lvish()` scales its weights, counts
its default epochs and treats duplicates was found from its outputs.

1. **One optimizer.** `umap()`'s SGD is now `sgd_layout()`, shared by
   `C_umap_sgd()` and `C_largevis_sgd()`, which set only the gradient
   (uwot's `largevis_gradient`, clipped to 5). So it is synchronous: each
   epoch's gradients from its start, then Adam. The paper's asynchronous
   SGD depends on thread scheduling, and is not offered; the help page
   says so.
2. **Weights from `tsne()`'s sparse affinities** (`C_tsne_p()`), whose
   binary search takes the same steps as uwot's `perplexity.h`; nothing was
   ported from that header. Its `sexp_f32` argument takes `NA`, for a
   perplexity not rounded to single precision (scikit-learn's habit, kept
   for `tsne()`). `tsne_scale()` is shared too.
3. **`perplexity`, `n_neighbors` and `n_epochs` are `'auto'`**, not the
   signature's `50`, `NULL`, `NULL`: the package's scheme since. Perplexity
   50, or (n - 1) / 3 when smaller (as `tsne()`), or a third of a given
   `n_neighbors`; `n_neighbors` 3 times the perplexity, counting the sample
   itself, as in `umap()` and `lvish()`.
4. **`n_epochs = 'auto'` is the paper's rule**: 10,000 sampled pairs per
   sample (its 10,000 million for 1 million nodes, "proportional to the
   number of nodes"), so round(10000 n max(w) / sum(w)) epochs. `lvish()`
   uses the original program's 1e9 pairs for small data by the same
   formula, 2 to 6 million epochs for 100 samples. On five data sets of 60
   to 1,500 samples, the paper's rule kept neighbours as well as `lvish()`
   (serial) in the 5000 epochs that its help page suggests, and more epochs
   gained little.
5. **`init`**: `'pcoa'` (uwot's `spca`), `'random'` (its `lvrandom`), or a
   matrix. No `'spectral'`: `umap()`'s is for its own graph, and the PCoA
   start already keeps the overall layout.
6. **Duplicate samples** are neighbours of each other. `lvish()` takes the
   first of a sample's zero distances for the sample itself, so drops a
   duplicate; not copied.
7. **`umap_pcoa_init()`** used R's `scale()` and `sd()`, whose long double
   differs between platforms; `C_umap_scale()` replaces them for `umap()`
   too (its spectral starts, and every stored value, are unchanged).
8. **Title** "LargeVis of ...": the paper gives no longer name.
9. No fit statistic is returned: the objective has no natural scale, unlike
   t-SNE's divergence.

**Agreement with `lvish()` (uwot 0.2.5)**:
weights to 1e-14 relative (7 settings, Euclidean and Bray-Curtis); layouts
from the same start and seeds identical to the last bit for 5 to 300 epochs,
two values of `repulsion_strength`, 2 and 3 axes, on x86-64 Linux (the tests
ask for 1e-5). With a maths library whose functions were moved by an ulp,
the results didn't change.


## Status

LargeVis (Tang et al. 2016) is a neighbour-embedding method that came
between t-SNE and UMAP. It builds a kNN graph with t-SNE-style
perplexity-calibrated weights, then optimises a layout by negative
sampling with a LargeVis-specific gradient. UMAP has largely replaced it,
and the original C++ code has been abandoned since 2016. It's last on the
list, but cheap: mieco's `umap()` already follows the uwot headers that
contain LargeVis's gradient.


## Licensing

- **Port from:** uwot's C++ headers in `inst/include/uwot/`:
  `gradient.h` (`class largevis_gradient`), `perplexity.h` and `epoch.h`.
  Each is **BSD-2** ("Copyright 2020 James Melville"; checked 2026-11-18),
  **even though the uwot R package is GPL-3**.
  - Port only these headers. Don't read uwot's `R/` or `src/` wrappers,
    which are GPL-3; for the R-level defaults, use `lvish()`'s
    *documentation*.
  - `src/umap.c` already carries the uwot BSD-2 notice (see
    `inst/COPYRIGHTS`). Extend that stanza to cover the new files.
- The original lferry007/LargeVis is Apache-2.0, with its copyright line
  left blank. It uses GSL (GPL) for random numbers, so don't port it.


## Design

- **Signature:** `largevis(dm, n_axes = 2L, perplexity = 50, n_neighbors = NULL, n_epochs = NULL, learning_rate = 1, negative_sample_rate = 5, repulsion_strength = 7, init = 'pcoa', seed = 0L, cpus = n_cpus())`.
  - The defaults are those of uwot's `lvish()` documentation: perplexity
    50, repulsion_strength 7 (LargeVis's γ), negative_sample_rate 5, and
    n_neighbors 3 × perplexity. Verify them against the documentation.
  - Share `umap()`'s argument names where they mean the same thing
    (`n_epochs`, `learning_rate`, `negative_sample_rate`,
    `repulsion_strength`, `init`, `seed`). `repulsion_strength` is also
    `lvish()`'s name; don't call it `gamma`, which means something else in
    `phate()`.
- **Result:** an `mieco_ord` matrix with columns `LargeVis1..`; `eig`
  and `prop` are `NA`. Attributes `perplexity`, `n_epochs`.
- **Wrapper:** joins `ORDINATIONS`, with aliases `largevis` and `lvish`.
- **Masking:** none (uwot's is `lvish`).


## Build

- Perplexity calibration: reuse `tsne()`'s binary search (`src/tsne.c`)
  or uwot's `perplexity.h`; use whichever mieco's tsne already matches.
- Layout: `src/umap.c`'s batch SGD, with the LargeVis gradient swapped
  in. Keep the deterministic, thread-count-independent batching that
  `umap()` uses.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots".

- The title comes from `ord_result()` automatically: pass
  `from = dv$title` (the input distance matrix's title, from
  `dist_vector()`), e.g. "LargeVis of Bray-Curtis Dissimilarity". The
  existing `plot.mieco_ord()` uses it.
- The existing plot types need no extra attributes.
- Test: `display$title` for one call.

## Tests

- Affinities equal uwot's (an `lvish()` fixture, GPL, output-only) at
  1e-12.
- The SGD from the same start and seeds is bit-identical on Windows
  x86_64, as for `umap()`.
- Final quality (neighbours kept) is comparable to `lvish()`'s.
- Results are identical for any `cpus`; a smoke-test line.


## Docs

- An Rd page that says UMAP is usually preferable.
- The method table in `vignettes/ordination.Rmd`, and NEWS.


## References

- Tang, J., Liu, J., Zhang, M., & Mei, Q. (2016). Visualizing large-scale
  and high-dimensional data. *Proceedings of the 25th International
  Conference on World Wide Web*, 287–297.
