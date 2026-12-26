# mieco for Python

Microbial ecology statistics from [mieco](https://github.com/cmmr/mieco),
computed by the C library that its R package uses, so with the same results.
The package needs NumPy; pandas and SciPy are used when they are there.

**In development.** So far the C library can run few of mieco's 389 functions
by itself, and only those are here: `mieco.functions()` lists them. For the
others, use the R package or its command line, whose results Python reads.

**What is native today:**

- alpha diversity: all 32 metrics, `shannon()`, `hill()`, `chao1()`, `faith()`
  and `mpd()` among them, and `alpha_div()`, which runs one by its name:
  `mieco.alpha_div(counts, "simpson")`.
- distances: all 59 metrics, `bray()`, `jaccard()`, `aitchison()`, the five
  UniFracs, `beta_mpd()` and `philr_distance()` among them, and `beta_div()`,
  which runs one by its name: `mieco.beta_div(counts, "bray")`.
  `clust="average"`, another of R's `hclust()` methods or `"pcoa"` puts the
  samples in the order of that clustering, as in R; `.attrs["order"]` has
  each one's place in the input (from 1).
- tests of alpha diversity: `alpha_wilcoxon()`, `alpha_ttest()` and
  `alpha_kruskal()`, with their pairwise, paired and stratified forms and
  `split=`; see "Sample metadata".

## Install

```
pip install git+https://github.com/cmmr/mieco
```

It is compiled as it is installed: that takes a C compiler (GCC or Clang) and
about a minute. On Windows the compiler must be MinGW-w64 (UCRT), not
Microsoft's.

## Two minutes

```python
import mieco

mieco.functions()  # what Python can run
mieco.has("shannon")  # whether it can run this one

# Samples in rows, features in columns: an array, a DataFrame, a sparse matrix.
import pandas as pd

counts = pd.DataFrame(
    [[162, 2, 0, 0], [793, 4, 0, 0], [22, 2, 498, 2], [1, 611, 1, 1]],
    index=["Saliva", "Gums", "Nose", "Stool"],
    columns=["Streptococcus", "Bacteroides", "Corynebacterium", "Haemophilus"],
)

if mieco.has("shannon"):
    h = mieco.shannon(counts)  # or mieco.call("shannon", counts=counts)
    h.values  # a NumPy array
    h.names  # ['Saliva', 'Gums', 'Nose', 'Stool']
    h.to_frame()  # a DataFrame: sample, shannon
    h.title, h.history  # what it is, and how it was made
    h.save("shannon.moxi")  # for R, or the mieco command line
    help(mieco.shannon)

# A result that R wrote: mieco bray --counts table.tsv --result bray.moxi
d = mieco.read_result("bray.moxi")
d.to_square(), d.labels  # distances as a square array
```

A `mieco.Result` works where NumPy takes an array (`np.log(h)`; for `h * 2`,
write `h.values * 2`), and given to another mieco function it carries its
history along. Distances are in the order
of SciPy's condensed form, so `d.values` goes into
`scipy.cluster.hierarchy.linkage()` as it is.

## Sample metadata

```python
meta = pd.DataFrame({"site": ["gut", "skin", ...], "subject": [1, 1, 2, ...]}, index=samples)
h = mieco.shannon(counts)
mieco.alpha_wilcoxon(h, "site", meta)                         # a column of `data`,
mieco.alpha_wilcoxon(h, meta["site"])                         # or its values
mieco.alpha_wilcoxon(h, "site", {".sample": samples, "site": sites})   # without pandas
r = mieco.alpha_kruskal(h, "site", meta, split="season")      # a test in each season
r.to_frame()
```

Models are formulas as text, and what R takes as `...` are arguments of any other
name:

```python
r = mieco.alpha_lm(h, "~ site * day + (1 | subject)", meta, term="site", pairwise=True, at={"day": [0, 7]})
mieco.Result(r.node.attrs["pairwise"]).to_frame()
mieco.varpart(counts, data=meta, soil="~ ph + clay", place="~ x + y")
```

Samples are matched to the metadata by name when both have names (a Series'
or a DataFrame's index), else in their order. Samples with a missing value in a
variable that the call uses are left out, with a warning. Text is put in order
by its characters' codes, as in R's mieco; a categorical column has its own.

## Fitted models and new samples

```python
model = mieco.random_forest(train, "disease", meta)           # or splsda(), diablo(), elastic_net(), coda_lasso(), ...
model.predict(test)                                           # as R's predict()
model.predict(test, type="prob")
```

## Studies: moxi files and BIOM tables

```python
study = mieco.read_moxi("study.moxi")        # github.com/cmmr/moxi
study = mieco.read_biom("table.biom")        # BIOM 1.0 (JSON) or its classic table, not HDF5
study = mieco.Dataset(counts, data=meta, taxonomy=ranks, tree="tree.nwk")

study.counts, study.samples, study.features  # an array, the samples in rows; and names
study.data, study.taxonomy, study.tree       # DataFrames, and a Result; None for what it hasn't

mieco.faith(study)                           # with its tree
mieco.da_wilcoxon(study, "site")             # a column of its own metadata
mieco.permanova(mieco.bray(study), "~ site + ph", data=study)
study.save("study.moxi"), study.save("table.biom"), study.save("table.tsv")
```

A `mieco.Dataset` holds a study in the form that the C library reads, so nothing is
converted from call to call. It never changes, and threads can share it.

## Plots

```python
ord = mieco.pcoa(mieco.bray(counts))
fig = ord.plot(groups="site", data=meta, ellipses="data")     # R's plot_scatter(), a mieco.Figure
fig.save("pcoa.svg")                                          # needs nothing else
fig.save("pcoa.png", dpi=200)                                 # drawn by matplotlib, if installed
ax = fig.draw().axes[0]                                       # its Axes, to add to
```

mieco's core lays the figure out, the same as in R, and a notebook shows it. The
scatter of an ordination is there so far, with all of R's arguments
(`help(mieco.Result.plot)`); a result's `.plots` names those that R draws of it.
Colours are `"#RRGGBB"` or some thirty names with R's meaning (`"green"` is
`#00FF00`). `col={"gut": "tomato", "skin": "navy"}` gives them by group.

## Errors and warnings

| | |
|:--|:--|
| `mieco.InputError` (a `ValueError`) | the data or an argument is wrong; `.arg`, `.samples` and `.columns` (of the metadata) say which, when known (`.sample` is the first sample), and `.kind` is R's class for it, when it has one (`"mieco_match_error"`) |
| `mieco.Error` (a `RuntimeError`) | the computation failed |
| `mieco.NotNativeError` (a `mieco.Error`) | only R has the function so far (`.fn` is its name), or what a valid argument asks for (`.arg` is that one's name, else `None`) |
| `mieco.MiecoWarning` | a warning, through Python's `warnings`. Some have a `.kind`, R's class for them (`"mieco_invalid_distances"`), and the `.samples` they are about. Samples left out for a missing value (`"mieco_na_dropped"`) come with the `.columns` that lack it, `.n_dropped` and `.n_used` |

Where an argument is `"auto"` (its default), mieco says what it chose, such as
`pseudocount = 0.5: half the smallest value above zero.` That is no warning: it
goes to Python's `logging`, to the logger `mieco` at the level `INFO`
(`logging.basicConfig(level=logging.INFO)` shows it), and it is in the result's
`.history`.

Ctrl-C stops a call. Several threads may call mieco, and take turns: one call
already uses all the cores (`cpus=`).

## Types

What a function is given:

| Python | R |
|:--|:--|
| `None` | `NULL` |
| `bool`, an array of bool | logical |
| `int`, an array of any integers | integer, which has 32 bits: **a larger value is an error**; give it as a float |
| `float`, an array of floats up to 64 bits | double |
| `str`, an array of text | character |
| a list of values of one kind (`None` for a missing one) | a vector; numbers for an argument that is a number are doubles |
| another list, a tuple; a dict | a list; a list with names |
| a 2-d array | a matrix |
| a DataFrame, where a function takes counts or distances | a matrix with its index and columns as names (none for pandas' own 0, 1, 2, ...) |
| a DataFrame elsewhere (`data=`) | a data frame. Categorical columns are factors, ordered or not; dates are dates; text, bool, integers and floats as above; times of day are an error |
| a dict of columns, for `data=` | a data frame. The samples' names, if any, are the column `".sample"`; otherwise the rows are the samples in their order |
| a SciPy sparse matrix or array | the Matrix package's `dgCMatrix` |
| a `mieco.Result` | itself, history included |
| a `mieco.Dataset` | as a moxi object: the counts, the metadata or the tree in it, by the argument |
| a function, for `pairs=` | a function: called with the positions of two samples, **from 1**, the lower one first, for each pair in the order of the distances. It returns whether the pair is wanted |

**Not copied:** float64 and int32 arrays without gaps, whether they lie row by
row or column by column, the values of `csc` and `csr` matrices, and DataFrames
that hold such an array. (An array that lies row by row is copied where the
result has the table's own shape, as `rarefy()`'s.) Anything else is converted
once.

A result's `.values` are a NumPy array for numbers and for true and false, a
list of `str` for text and factors, a dict or list for a list, and a DataFrame
for a data frame. `.node` is the whole of it, as R has it.

## Missing values

R tells a missing value, `NA`, from a number that can't be computed, `NaN`.

| | In a result | Given to a function |
|:--|:--|:--|
| numbers | a NaN, which `mieco.is_na(x)` tells from the others | `mieco.NA`, or `None` in a list. A NaN stays a NaN |
| integers, true and false | a masked array, when some are missing (else a plain one) | a masked array, or `None` in a list |
| text | `None` | `None` |
| a DataFrame | pandas' NA | anything that pandas calls missing, NaN too, is `NA`. (In a table of counts a NaN stays one) |

`mieco.NA` is a float: the NaN that R uses, bit for bit, so it survives any
array and any file. (It is a signalling NaN: NumPy may say "invalid value
encountered" the first time you compute with it.) In an int32 array, the
smallest integer, -2147483648, is R's missing value.

## Tests

```
pip install '.[test]' && pytest
```

`python/tests/data/` was written by the R package's command line
(`make_data.r`). `test_parity.py` makes the same calls in Python and compares
the files byte for byte; it skips the functions that aren't here yet.
