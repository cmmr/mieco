# mieco for Python

Microbial ecology statistics: diversity, distances, ordination, PERMANOVA and its
kin, differential abundance, networks, community typing and more, computed in
parallel C. The library is the one that the
[mieco](https://github.com/cmmr/mieco) R package uses, so the results are the same.

**Over 280 functions**, each with help and types of its own. The package needs NumPy alone;
pandas and SciPy are used when they are there. What only R has so far: models
that are fitted by mgcv, and some helpers.
`mieco.has("alpha_gam")` tells.

```python
import mieco

study = mieco.example()                                   # or read_moxi(), read_biom(), Dataset()
mieco.shannon(study).to_frame()                           # sample, shannon
dm = mieco.bray(study)
mieco.permanova(dm, "~ diet * day", data=study, by="terms").to_frame("table")
mieco.linda(study, "~ diet + (1 | subject)").to_frame()   # a row per feature
mieco.pcoa(dm).plot(groups="diet", data=study).save("pcoa.svg")
```

## Install

```
pip install git+https://github.com/cmmr/mieco
```

It is compiled as it is installed: that takes a C compiler (GCC or Clang) and
a minute or two. On Windows the compiler must be MinGW-w64 (UCRT), not
Microsoft's. The wheels that the project's workflow builds (Linux and macOS, x86-64 and
arm64; Windows) need no compiler, and serve every Python from 3.9 on.

The extras `pandas`, `scipy` and `plot` install what they are named for:
`pip install 'mieco[pandas,scipy,plot] @ git+https://github.com/cmmr/mieco'`.
The oldest that it is tested with, on Python 3.9: NumPy 1.19.3, pandas 1.1.3, SciPy 1.8 and
matplotlib 3.6.

**The command `mieco` comes along**: the C program of the same library, whose
commands are these functions (`mieco permanova --help`) and whose files
Python reads. To leave it out: `pip install . -C cmake.define.MIECO_CLI=OFF`.

## A study

```python
import numpy as np
import pandas as pd

# Samples in rows, features in columns: an array, a DataFrame, a sparse matrix.
counts = pd.DataFrame(
    [[162, 2, 0, 0], [793, 4, 0, 0], [22, 2, 498, 2], [1, 611, 1, 1]],
    index=["Saliva", "Gums", "Nose", "Stool"],
    columns=["Streptococcus", "Bacteroides", "Corynebacterium", "Haemophilus"],
)
h = mieco.shannon(counts)             # any function takes the table itself

meta = pd.DataFrame({"site": ["oral", "oral", "nasal", "gut"]}, index=counts.index)
ranks = pd.DataFrame({"Phylum": ["Firmicutes", "Bacteroidota", "Actinobacteriota", "Proteobacteria"]}, index=counts.columns)
tree = "((Streptococcus:1,Corynebacterium:2):0.5,(Bacteroides:1,Haemophilus:2):1);"  # or a file's path

mine = mieco.Dataset(counts, data=meta, taxonomy=ranks, tree=tree)
mieco.faith(mine)                     # with its tree
mieco.count_rollup(mine, "Phylum")    # by its taxonomy

mine.save("study.moxi")               # github.com/cmmr/moxi: all of it, in one file
mine.save("table.biom")               # BIOM 1.0 (JSON), or its classic table: "table.tsv"
mieco.read_moxi("study.moxi")
mieco.read_biom("table.biom")         # not HDF5: `biom convert --to-json` first

study.samples, study.features         # names
study.counts, study.to_frame()        # an array, the samples in rows; a DataFrame
study.data, study.taxonomy            # DataFrames; None for what it hasn't
study.tree                            # a Result
```

A `mieco.Dataset` holds a study in the form that the C library reads, so nothing is
converted from call to call. It never changes, and threads can share it. A SciPy matrix has
no names: give them as `Dataset(x, samples=..., features=...)`. So AnnData goes in as
`Dataset(a.X, data=a.obs, samples=a.obs_names, features=a.var_names)`.

### Columns that a study names

A study can say which columns hold the subject, the time and the processing batch of each
sample (`keys=`: `"subject"`, `"time"` and `"batch"`), and a moxi file keeps it. Functions can take these for `subjects`, `plots`, `states`, `time` and
`batch` where they aren't given, and the negative controls of `decontam()` from a column `samp_category`.
**They do so only when that is turned on**:

```python
visits = meta.assign(patient=["a", "b", "a", "b"], visit=["one", "one", "two", "two"])
mine = mieco.Dataset(counts, data=visits, keys={"subject": "patient"})

mieco.options.key_defaults = True     # False: off; None (the default): as MIECO_KEY_DEFAULTS=1 in the environment says
mieco.da_ttest(mine, "visit")         # subjects: column 'patient' (the file's subject_key), so the test is paired: ...
mieco.da_ttest(mine, "visit", subjects=None)   # unpaired: what is given is used, None too
mieco.options.key_defaults = None
```

Each such call says what it took (logger `mieco`, at INFO), and the result's `history` has it. These arguments can be
left out of any call, so that one which the function needs, `subjects` of `nmit()`, is missed when it is
called: an `InputError` that names the column, if the study has one. `help(mieco.options)` has the list.

## Groups, metadata and formulas

```python
meta = study.data
h = mieco.shannon(study)

mieco.alpha_wilcoxon(h, "diet", meta)                    # a column of `data`,
mieco.alpha_wilcoxon(h, meta["diet"])                    # or its values
mieco.da_wilcoxon(study, "diet")                         # a study has its own metadata
mieco.alpha_kruskal(h, "visit", meta, split="diet")      # a test in each diet

r = mieco.alpha_lm(h, "~ diet * day + (1 | subject)", meta, term="diet", pairwise=True, at={"day": [0, 14]})
r.parts                                                  # ['tests', 'pairwise']
r.to_frame("pairwise")
mieco.varpart(study, data=meta, design="~ diet + day", chemistry="~ ph")
```

Models are formulas as text, and what R takes as `...` are arguments of any other
name. Samples are matched to the metadata by name when both have names (a Series'
or a DataFrame's index), else in their order. Samples with a missing value in a
variable that the call uses are left out, with a warning. Text is put in order
by its characters' codes, as in R's mieco; a categorical column has its own.

Arguments have R's names, but for the few that Python can't write: `lambda_`,
`na_rm`. Where a choice is a method, its other names do too (`metric="Bray-Curtis"`).

## Fitted models and new samples

```python
table = study.to_frame()
model = mieco.random_forest(table[:-6], "diet", meta)    # or splsda(), diablo(), elastic_net(), coda_lasso(), ...
model.predict(table[-6:])                                # as R's predict()
model.predict(table[-6:], type="prob")
```

## Results

```python
r = mieco.alpha_kruskal(h, "visit", meta, pairwise=True)
r.kind, r.title               # what it is
r.to_frame()                  # its table, as R's as.data.frame() and the command's --out give it
r.parts                       # the names of all its tables
r.to_dict("pairwise")         # one of them without pandas: a dict of columns
r["p_value"].values           # R's result is a list here: its parts by name
r.history                     # how it was made, from the first function on
r.save("test.moxi")           # with its methods_text(), for R, the command line, and
mieco.read_result("test.moxi")

h.values, h.names             # a vector: an array, and the samples' names
np.log(h)                     # a Result works where NumPy takes an array

dm.to_square(), dm.labels     # distances as a square array
dm.values                     # the lower triangle, in the order of SciPy's condensed form

rare = mieco.rarefy(study, depth=1000)
rare.to_frame()               # a table as a DataFrame,
rare.to_sparse()              # as a SciPy csr array,
rare.values                   # or as an array: sparse, when a sparse table was given
```

Every function returns a `mieco.Result` (but for five that draw a table: "Plots", below). Given to another function, it carries its history
along. A table in any layout gives the same results, and a sparse one is not made dense where
the method allows it.

## Plots

```python
ord = mieco.pcoa(dm)
fig = ord.plot(groups="diet", data=study, ellipses="data")    # R's plot_scatter(), a mieco.Figure
fig.save("pcoa.pdf")                                          # or .svg, or .png: needs nothing else
fig.save("pcoa.png", dpi=300)                                 # (fig.png(dpi=300) is its bytes)
fig.save("pcoa.tiff")                                         # drawn by matplotlib, if installed
ax = fig.draw().axes[0]                                       # its Axes, to add to
```

mieco's core lays the figure out, the same as in R, and a notebook shows it. Every
plot of a result is there, with all of R's arguments (`help(mieco.Result.plot)`); a
result's `.plots` names those that it has.

`plot_composition()`, `plot_abundance()`, `plot_ternary()`, `plot_frequency()` and
`coda_dendrogram()` draw what they make of a count table. They return the figure, whose
`.table` is what R's return:

```python
fig = mieco.plot_composition(study, groups="diet", n_features=8, width=9)
fig.save("composition.svg")
fig.table.to_frame()                                          # what each bar is made of
```

Colours are named as in CSS and matplotlib (`"green"` is `#008000`, where R's is
`#00FF00`), or `"#RRGGBB"`; with matplotlib installed, also as it writes them (`"C0"`,
a tuple). `col={"fibre": "tomato", "control": "navy"}` gives them by group.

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

```python
try:
    mieco.da_wilcoxon(study, "colour", study)
except mieco.InputError as e:
    print(e.arg, e, sep=": ")      # groups: `groups` must be the name of a column of `data`, but 'colour' is not one.
```

`mieco.check()` finds what is wrong with a call without running it, and `mieco.resolve()` all of
it, for a form: which arguments apply, and why a choice can't be made. Both read what
`mieco.schema()` says of the function: its arguments, their types, limits, defaults and choices.

```python
form = mieco.resolve("alpha_test", {"test": "wilcoxon", "groups": "colour"}, {"columns": {"site": {"class": "categorical"}}})
for problem in form["problems"]:
    print(problem["arg"], problem["code"], problem.get("columns"))      # groups unknown_column ['colour']; groups missing None
print(form["params"]["contrast"]["active"])

[argument["name"] for argument in mieco.schema("shannon")["params"]]
```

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
| a list of numbers and text, for an argument that takes both (`max_features=[0.3, "sqrt"]`) | text, as `c(0.3, "sqrt")` is |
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

`python/mieco/_functions/` is written by `python data-raw/bindings/python_functions.py` from the
schema and R's help pages: run it after a change of these, or of which functions are
native. A test fails while it is stale, and others run every example of the help and every
block of this page. `python python/docs/make.py site` writes the reference as
web pages, with [pdoc](https://pdoc.dev).

`python/tests/data/` was written by the R package's command line
(`make_data.r`). `test_parity.py` makes the same calls in Python and compares
the files byte for byte; it skips the functions that aren't here yet.
