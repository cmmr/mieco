# The functions still computed in R

2026-12-29. 291 of the package's functions are calls of the core's (`native_fn()`, `R/native_call.r`;
[core_call.md](core_call.md), "R functions as calls of the native ones"). This is the list of those that
weren't when this work began, what each takes from R, and whether it can move; then what was moved, and how.

The list is every export of `NAMESPACE` whose body has neither `native_fn()` nor `native_predict()`, without
what computes nothing of its own: printing, the replay of plots (`plot_<kind>()`, one line each in `R/plot_fns.r`),
the command line (`mieco_cli()`), the schema (`mieco_schema()`, `mieco_check()`, `mieco_resolve()`), and accessors
(`list_*()`, `match_*()`, `is_mieco()`, `methods_text()`, `n_cpus()`, `mieco_data()`).

## The list

| Function | R code | What it takes from R | Can it move? |
|:--|:--|:--|:--|
| `geo_dist()` | 200 lines | nothing: reads two columns; its kernel is `geo_dist.c` | yes |
| `dbmem()` | 110 | nothing: `moran_space()`; `dbmem.c` | yes |
| `moran_i()` | 400 | nothing: sums, a normal's tail; `moran_i.c` | yes |
| `beta_partition()`, `beta_partition_multi()` | 210 | R's `split_run()`, for `split`; `beta_div.c` | yes, `split` with it |
| `subject_summary()` | 150 | nothing: plain sums by subject | yes |
| `composition_power()` | 220 | nothing: `chisq` quantile; `composition_power.c` | yes |
| `da_sensitivity()` | 700 | `withCallingHandlers()` around runs of `da_test()`, which is native | yes, by `mi_try()` around `mi_call()` |
| `alpha_gam()`, and `alpha_test(test = "gam")` | 900 | **mgcv** (GPL): `gam()`, `predict.gam()`, `summary.gam()`, `s()`, `nb()`, `betar()` | not now: below |
| `ord_surface()` | 600 | **mgcv**: `gam()`, `te()`, `nb()`, `tw()`; `glm()`, `poly()` for the plain surfaces | not now: below |
| `split_run()` (not exported; `R/split.r`) | 1,800 | nothing that is not R's own bookkeeping, but it runs *R* functions | goes with the last function that needs it: below |
| `coda_dendrogram()` | 450 | draws (`graphics::par()`) and returns a table; `log_ratio_coords`, `hclust_tree()` are the core's | the table yes, as a function of its own that the plot then reads: below |
| `plot_abundance()`, `plot_composition()`, `plot_ternary()`, `plot_frequency()` | 1,900 | the table that is drawn is made in R (kernels in C: `composition_barplot.c`, `ternary`), the drawing is the core's | yes, but it is a plot's work ([core_plots.md](core_plots.md)) |
| `alpha_table()`, `da_table()`, `result_parts()`, `split_level()` | 150 | only re-arrange a result | the core has the first three by name with a dot, for the other bindings; no numbers are computed |
| `read_biom()`, `write_biom()`, `read_moxi()`, `read_result()`, `write_result()` | 250 | R's objects of other packages around the core's readers | are calls of the core already, under other names |
| `blas_threads()` | 10 | sets R's BLAS | no: about R itself |
