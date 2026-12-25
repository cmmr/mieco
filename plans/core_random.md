# Random numbers in the core

Part A2 of `core_library.md`: one generator in the core, with the same
stream in every binding, on every platform and for any number of threads.

## Survey (2026-12-25, at 6aa8055)

**No function of mieco draws from R's generator.** No file under `src/`
calls `unif_rand()`, `norm_rand()`, `GetRNGstate()` or their kin, and no
code under `R/` (outside examples) calls `sample()`, `runif()`, `rnorm()`,
`set.seed()`. Every function that draws has a `seed` argument whose default
is `0L` (91 exported functions; an integer from -2147483647 to 2147483647;
`NULL` is an input error), so a call without a seed already gives the same
result every time. That is the rule of `plans/README.md` ("Random parts take
`seed = 0L` and use PCG, never R's RNG. mieco never touches `.Random.seed`").
The Python package and the program in C have no function that draws yet.

So there was one generator already, PCG32 (`pcg_basic.c`, Apache-2.0), one
stream per independent piece of work, never per thread. What the survey
found instead is in "What was wrong" below.

| Functions | Kernel (draws there unless said) | What is drawn, and the stream |
|:--|:--|:--|
| `permanova()`, `dist_test()`, `anosim()`, `mrpp()`, `permdisp()`, `mantel()`, `mantel_partial()`, `mantel_correlogram()`, `mantel_regression()`, `phylo_signal()`, `moran_i()`, `mirkat()`, `simper()`, `envfit()`, `procrustes_test()`, `coinertia()`, `capda()`, `cca()`, `rda()`, `capscale()`, `dbrda()`, `varpart()`, `varpart_hierarchical()`, `forward_select()`, `principal_response_curves()`, `indicator_species()`, `cross_assoc()`, `assoc_pearson()`, `assoc_spearman()`, `assoc_network_compare()`, `species_accumulation()`, `species_pool_accumulation()`, `distance_decay()` | `permute.c`, `perm_source_get()`; for `plots`, R's `block_perms()` moves whole plots by its permutations (`C_perm_indices`) | permutation k: (seed, k); pair p of a pairwise test: seed `pair_seed(seed, p)` |
| `permanova_power()` | `power.c` | study s: (`pair_seed(seed, s)`, 0); its permutations: streams 1, 2, ... |
| `alpha_power()` (resampling) | `power.c` | as above |
| `rarefy()`, `qmp_rarefy()`, `rarefaction_curve()`, `alpha_div_rarefied()`, `beta_div_rarefied()`, `feast(depth =)` | `rarefy.c` | sample s: (seed, s); iteration t: seed + t - 1 (made in R) |
| `sourcetracker()` | `sourcetracker.c` | chains and rarefactions, stream by role, sink and restart |
| `dirmult_ttest()`, `dirmult_lm()` | `dirmult.c`, `dirmult_lm.c` | draw d of sample s: (seed, d (n + 1) + s); the scale model's: + n |
| `composition_power()` | `composition_power.c` | draw b of size s |
| `sparcc()`, `spiec_easi_mb()`, `spiec_easi_glasso()`, `assoc_pairs()` and `assoc_network()` through them | `sparcc.c`, `spiec_easi.c` | draw and feature; subsample b |
| `secom_pearson()`, `secom_spearman()`, `secom_dcor()` | `secom.c` | pair; split |
| `assoc_cohesion()`, `assoc_network_random()`, `assoc_network_robustness()` | kernels of those names | draw |
| `ancombc_dunnett()`, `ancombc_trend()`, `corncob()`, `maaslin3()`, `alpha_clme()`, `lefse()`, `titan()`, `combat_seq()`, `conqur()`, `conqur_tune()`, `percentile_norm()`, `hill_extrapolation()`, `hill_standardize()`, `volatility()` | kernels of those names | feature, bootstrap, or both |
| `beta_partition_multi()` | `beta_div.c` | draw r |
| `beta_nti()`, `raup_crick_bray()`, `raup_crick_null()`, `assembly_processes()`, `icamp()`, `mpd_ses()`, `mntd_ses()`, `nodf_test()`, `niche_breadth_test()`, `stochasticity_ratio()` | `assembly.c`, `phylo_structure.c`, `null_models.c`, `nestedness.c`, `niche_breadth.c`, `stochasticity_ratio.c` | null table r, by sample where it can be |
| `dmm()` | `dmm.c` | start s |
| `nmds()`, `mds()` | `nmds.c` | start s |
| `tsne()`, `umap()`, `largevis()`, `pacmap()` | `tsne.c`, `umap.c`, `pacmap.c`; random starts of the last three are asked for in R (`C_umap_rand`, `C_rng_dist`) | one stream per use; `pacmap()`'s pairs per point |
| `random_forest()`, `feature_volatility()` | `random_forest.c` | tree t; folds from stream 2^62 on, made in R by `C_rf_shuffle` |
| `elastic_net()`, `coda_lasso()`, `coda_lasso_pairwise()`, `splsda_tune()`, `diablo_tune()` | `rf_folds()` in R, by `C_rf_shuffle` | folds |
| `first_differences()`, `first_distances()` (`replicates = 'random'`) | R, by `C_rng_dist` | one value per subject and state |

`da_test()`, `dist_test()`, `da_sensitivity()` and the like pass `seed` to
the functions above.

**Threads** take tasks; a stream belongs to a task. No result depends on
`cpus`.

**Generators that are not PCG**, all with no use of R's state:

- NumPy's MT19937 and scikit-learn's xorshift in `random_forest.c`: the
  forest scikit-learn grows from `numpy_random_state =`, `ctf()`'s start
  (gemelli's `RandomState(42)`), and the split of `feature_volatility()`.
  They reproduce a reference's own results and stay.
- `umap()`'s and `largevis()`'s inner loop seeds PCG as uwot does, on
  uwot's stream constant, so that a layout given uwot's seeds is uwot's.
  It stays; only the numbers that seed it are mieco's streams.
- Starts from fixed numbers, whose value does not matter to the answer
  (`lanczos.c`, `pcoa.c`, `rpca.c`, `dbrda.c`, `dca.c`, `euler.c`, the
  quantile sample of `nmds.c`): PCG with constants, no `seed`. They stay.
- mgcv, called by `alpha_gam()` and `ord_surface()`, seeds R's generator
  itself with a fixed seed; mieco puts R's state back as it was.

### What was wrong

1. **Neighbouring streams were not independent.** PCG's reference seeding
   puts `seed` and the stream number into the state almost as they are, so
   the states of streams k = 1, 2, 3, ... at any step are an arithmetic
   progression, and seeds s and s + 2 have the same first output on streams
   k + 1 and k. Measured over 4,000 seeds, 999 streams each: the
   chi-squared statistic, over its degrees of freedom, of the n-th draw's
   top four bits across the streams of a seed is 1.22, 0.98, 1.19, 0.67,
   1.33 for n = 1, 2, 3, 4, 8 (1 expected, standard error 0.006). The
   numbers of permutations beyond a cut-off with seeds s and s + 2 are
   correlated (0.085, 0.042, 0.039 for 10, 20, 6 samples; standard error
   0.016), and with 6 samples the p-value averaged over those seeds is
   0.0035 from the exact one (0.3).
   The chi-squared values at least cannot be chance; the standard errors take
   the seeds as independent, which they were not.
   *How much it mattered*: little. Against exact p-values (all the
   permutations listed, 5 to 12 samples, 999 and 9,999 permutations, 400
   seeds) the root mean square error of a p-value was 0.85 to 1.25 times
   what independent permutations give (0.93 to 1.07 after the change), and
   never more than 4.1 standard errors. No published kind of result was
   wrong; but "try another seed" was not an independent look,
   and the size of the Monte Carlo error was not what theory says.
2. **`rarefy()` drew with `%`** (`output % n`): biased by up to n / 2^32 for
   a sample of n observations (2e-4, relatively, at a million).
   `sourcetracker()`'s own copy did too.
3. **Normal, gamma, binomial and hypergeometric draws used the C library's
   `log()` and `exp()`**, whose last bit is the platform's. A gamma draw
   could differ in its last bit, which nothing notices, but
   `pacmap(init = 'random')` starts from normal draws and amplifies it.
4. A bounded draw was written four times (`mieco_core.h` twice,
   `assembly.c`, `titan.c`), and a Fisher-Yates shuffle about ten.

## Design

### The generator: PCG32, as before

`pcg32_random_r()` of `pcg_basic.c` (O'Neill 2014; the reference C code,
Apache-2.0, already credited): 64 bits of state, 2^63 sequences, 32 bits a
draw, period 2^64.

Considered: **Philox/Threefry** (Random123, BSD-3), counter-based, whose
streams are independent by construction, but which computes a block of
ten or more rounds to give any number (most streams here are short), and
draws that reject (gamma, bounded integers) must
carry a counter anyway; **xoshiro256\*\*** (public domain), 256 bits of
state to fill per stream, and streams by jumping, which suits one stream
per thread, not a million short ones; **SplitMix64**, one sequence only
unless its increment varies. PCG32 is in the package, ported, credited and
fast to seed, and once its seeding is mixed it passes every check that the
others would be chosen for. Keeping it also keeps uwot's layouts.

### From `seed` to a stream

A piece of work that can be done on its own (a permutation, a sample, a
draw, a feature) has its own stream, named by two numbers: the call's
`seed` and a stream number that the kernel counts, never the thread.
`pcg32_seed_stream(rng, seed, stream)`, and `rng_seed()` for an `rng_t`,
start it:

    a     = mix(seed + G)
    state = mix(a + G * (stream + 1))        G = 0x9E3779B97F4A7C15
    PCG's own seeding, from (state, sequence = stream)

`mix` is SplitMix64's finalizer (Steele, Lea & Flood 2014; Stafford's
"variant 13"), a bijection of 64 bits, and G is odd. So for one seed no two
streams have the same state or the same sequence; for one stream no two
seeds have the same state; and neighbours are unrelated. A negative seed is
sign-extended to 64 bits. Nothing else in the core may seed PCG from a
user's `seed`; `pcg32_srandom_r()` is for constants and for uwot's loop.

A function that needs several families of streams takes them from ranges of
stream numbers that cannot meet, or from a second seed by `pair_seed()`.

### Draws

In `random.h` and `random.c` (what was `rng_dist.c`), and
`rng_binomial.c` for what is NumPy's. Logarithms and exponentials are
`fixed_math.h`'s, and all else is what IEEE 754 rounds one way, so **every
draw is the same bits on every platform**. (`fx_log()` took three times as
long as the C library's `log()`, and half as long again for
`dirmult_ttest()`; so `fx_qlog()`, a port of Arm's `log()`, which takes no
longer.)

| | Method |
|:--|:--|
| integer below a bound | `rng_below()`, `pcg32_below()`: Lemire (2019), exact; `pcg32_bounded()`: pcg-cpp's rejection, exact, as uwot uses |
| uniform on (0, 1) | 52 bits, (k + 1/2) / 2^52 |
| normal | Marsaglia & Bray's (1964) polar method |
| exponential | inversion, -log(U) |
| gamma, and its log | Marsaglia & Tsang (2000) |
| binomial | inversion, or BTPE (Kachitvichyanukul & Schmeiser 1988): NumPy's |
| Poisson | products of uniforms below a mean of 10, else PTRS (Hörmann 1993): NumPy's |
| multinomial | conditional binomials: NumPy's |
| hypergeometric | HRUA (Stadlober 1990): NumPy's |
| shuffle | Fisher-Yates (Durstenfeld 1964), exact |
| k of n | the first k steps of a Fisher-Yates shuffle |
| k of n, weighted | the k smallest of E_i / w_i, E_i exponential (Efraimidis & Spirakis 2006): each pick has probability in proportion to the weights left, as R's `sample(prob =)` |

### `seed = NULL`

The task asked what `NULL` means in each binding, expecting R's functions to
draw from R's generator. They do not: `NULL` is an input error, the default is
0, and mieco never touches R's state, which is the rule of `plans/README.md`.
**That was left as it is.** A `NULL` that draws a seed from R's generator
advances `.Random.seed`, and as a default it would make every example, stored
value and report depend on the session. `?mieco_seed` gives the one line that
does it for who wants it: `seed = sample.int(.Machine$integer.max, 1)`. See
"Open decisions".

What a run needs to be repeated is in the result already: `history` holds
every argument that is not the default, `seed` too, and the default is a
documented 0.

## Built (2026-12-25)

| File | What | From |
|:--|:--|:--|
| `src/core/random.h`, `random.c` (was `rng_dist.c`), `src/r_random.c` (was `r_rng_dist.c`) | streams, bounded integers, shuffles, samples, continuous distributions | mieco's own, from the papers named in `random.c`; the mixer from Steele et al. (2014) with Stafford's published constants. MIT |
| `src/core/rng_binomial.c` | `rng_pois()` added | NumPy 2.3.5's `random_poisson*()`, BSD-3, as the rest of the file |
| `src/core/fixed_math.{h,c}` | `fx_qlog()` | `log()` of Arm's Optimized Routines v24.01, MIT, as `fx_exp()` |
| `src/core/pcg_basic.c` | unchanged | Apache-2.0 |

No kernel uses `rng_exp()`, `rng_pois()` or `rng_sample_weighted()` directly
yet (the last uses the first).

**Moved**: every kernel that turned a `seed` into PCG's state itself now calls
`pcg32_seed_stream()` or `rng_seed()`, but `secom.c` (below). `rarefy.c`,
`sourcetracker.c`: bounded draws. `assembly.c`, `titan.c`: their own bounded
draws are gone. `titan.c`, `random_forest.c`, `network_robustness.c`,
`spiec_easi.c`, `power.c`: `pcg32_shuffle()` and `pcg32_sample()`. `lefse.c`,
`nmds.c` and `beta_div.c` read a negative seed as the rest do.

**Seeded results that changed**: those of every function in the survey's
table, but `secom_*()`; and of what is computed from them (`assoc_pairs()`,
`assoc_network()` and its kin on a `sparcc()` result). In the 98 changed
probes of `test-probes.r` nothing without a seed behind it moved.

**Tests**: `test_random()` in `test_core.c` (PCG's demo; streams against the
same arithmetic in Python; 16 kinds of draw against their distribution
functions, by chi-squared with 1e5 draws; a hash of the bits of 20,000 draws of
each; the independence of neighbouring streams and seeds, which fails in 9 of
its 12 checks with the old seeding; 1 and 4 threads).
`tests/full/build/test-core_random.r` (against R's distributions; every
function with a `seed`, under three states and kinds of R's generator and on
1 and 2 threads: the same result, and `.Random.seed` as it was, absent too),
and its twin in the validation tier (a grid of parameters, 20 seeds; ordered
weighted samples; permutation p-values against the exact one over 2,000
seeds; R's state under every function of the package). `rarefy()`'s stored
tables are reproduced by a separate implementation in Python
(`data-raw/expected/rarefy.py`).

**References**: some fixtures hold a reference's results on mieco's draws, and
those entries alone were made again: vegan's `adonis2()`
(`power_analysis.rds`), ALDEx3 (`da_plots.rds`, `dirmult_lm.rds`), Qurro
(`log_ratio_plots.rds`), indicspecies (`indicator_species.rds`: p-values
only) and pandas (`rarefaction_curve.rds`). On the old draws, today's vegan,
ALDEx3 and pandas give the old values exactly. `rarefy.rds` and
`regression.rds` hold mieco's own. No tolerance was changed. Of the
comparisons of p-values with a reference's own permutations, by their
tolerance: `alpha_clme()` 0.34 of it (0.55 before), `permanova()` 0.17 (0.51).

**The full validation tier** was run on the change (136,467 results): the
fixtures above and one probe that had passed with seed 0 by luck (CSS on a
rarefied sample of one taxon, which 1 seed in 61 gets through; now in
`SCHEMA_PROBE_SKIP`) were all that failed, but for `test-feast.r`, line 183
(`feast()` against `sourcetracker()`: 0.09 apart, 0.05 allowed), which fails on
main in the same way, for 40 seeds of 40, before and after.

**Speed**, one thread, before and after: `rarefy()` 0.16-0.20 to 0.13 s,
`dirmult_ttest()` 1.3-1.7 to 1.3-1.5 s, `permanova()`, `sparcc()`, `titan()`,
`hill_extrapolation()`, `niche_breadth_test()`, `composition_power()` the same
within the machine's noise.

## Decided and built (2026-12-25, after)

- **`secom.c`** seeds by `pcg32_seed_stream()` and shuffles by
  `pcg32_shuffle()` and `pcg32_sample()` (the same draws as its own loops).
  Nothing in the core seeds from a user's `seed` in any other way now. The
  results of `secom_*()` change by chance alone: over 200 seeds of one table,
  the mean p-value of a pair (199 permutations) differs by 0.008 at most, in
  units of its standard error by 1.2 (root mean square; 2.6 at most, of 42
  pairs), and the thresholds that cross-validation picks have the same
  distribution (Kolmogorov-Smirnov, p = 0.54). Their three stored probes, and no
  others, were made again.
- **`ancombc_dunnett()`** draws the normal, then the gamma. That is what gcc on
  x86-64 did: counts on t statistics are the same as before, so no stored value
  moved. `test_core.c` has the counts, for the other compilers.
- **`assembly_processes()`**: beta NTI draws from `seed`, as `beta_nti(seed =)`
  does, and RC_bray from `pair_seed(seed, 1)`. So `rc_bray` is no longer
  `raup_crick_bray(seed = seed)`'s; the help says so.
- **`@seealso [mieco_seed]`** on `alpha_power()`, `permanova_power()` and
  `cross_assoc()`.

Of the list below, 1, 2, 3 and 6 are done; 4 and 5 are left.

## Left for a following worker

1. `src/core/secom.c`: `pcg32_srandom_r()` at three places (`sc_worker`'s
   permutations, the splits of the cross-validation, `secom_perms()`) becomes
   `pcg32_seed_stream()`. In a trial of this only the three `secom_*()` probes
   changed: `Rscript data-raw/expected/regression.r` after it.
2. `src/core/ancombc.c`, line 1854 (the bootstrap of Dunnett's test): `rng_norm(&rng) / sqrt(2 *
   rng_gamma(&rng, ...))` leaves it to the compiler which is drawn first, so
   `ancombc_dunnett()` on t statistics can differ between compilers. Draw the
   normal into a variable first. (The only such expression in the core.)
3. `@seealso [mieco_seed]` in `R/power.r` and `R/cross_assoc.r`.
4. Draws that R code asks for by `.Call` (all from the core's streams; they
   move with their functions): `rf_folds()` (`random_forest()`,
   `elastic_net()`, `coda_lasso()`, `splsda_tune()`, `diablo_tune()`), the
   split of `feature_volatility()`, `long_pairs()`, `block_perms()` and
   `prc_plot_perms()`, the random starts of `umap()`, `largevis()` and
   `pacmap()`, `rarefied_seeds()`, `assoc_network_compare()`'s and
   `varpart_hierarchical()`'s permutations.
5. Shuffles written out in place, right as they are, could call
   `pcg32_shuffle()`: `permute.c` (within strata), `assembly.c`,
   `assoc_cohesion.c`, `sourcetracker.c`, `nestedness.c`, `batch_conqur.c`.
6. `assembly_processes()` gives `beta_nti()` and `raup_crick_bray()` the same
   seed, so the two null models draw from the same streams. They use the
   numbers for different things; `pair_seed()` would part them.

## Open decisions

- **`seed = NULL`.** Recommended: leave it an error. If it is wanted: in R's
  glue (never the core) a seed drawn by `sample.int()`, in Python by
  `secrets`, in the program by `getrandom()` or its like; written to the
  result's `history` as the number drawn; and never the default.
- **Rarefaction by `rng_hypergeom()`**, one draw per feature instead of one
  per observation, would be far faster for deep samples, but a smaller depth
  would no longer keep a subset of a larger one's (`?rarefaction_curve`,
  "Nested rarefactions"). Recommended: keep the nesting.
