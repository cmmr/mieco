# mieco for Python

Microbial ecology statistics from [mieco](https://github.com/cmmr/mieco),
computed by the C library that its R package uses, so with the same results.
The package needs NumPy; pandas and SciPy are used when they are there.

**In development.** So far the C library can run few of mieco's 387 functions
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
    h.save("shannon.json")  # for R, or the mieco command line
    help(mieco.shannon)

# A result that R wrote: mieco bray --counts table.tsv --result bray.json
d = mieco.read_result("bray.json")
d.to_square(), d.labels  # distances as a square array
```

A `mieco.Result` works where NumPy takes an array (`np.log(h)`; for `h * 2`,
write `h.values * 2`), and given to another mieco function it carries its
history along. Distances are in the order
of SciPy's condensed form, so `d.values` goes into
`scipy.cluster.hierarchy.linkage()` as it is.

## Errors and warnings

| | |
|:--|:--|
| `mieco.InputError` (a `ValueError`) | the data or an argument is wrong; `.arg` and `.sample` say which, when known |
| `mieco.Error` (a `RuntimeError`) | the computation failed |
| `mieco.NotNativeError` (a `mieco.Error`) | only R has the function so far (`.fn` is its name), or what a valid argument asks for (`.arg` is that one's name, else `None`) |
| `mieco.MiecoWarning` | a warning, through Python's `warnings`. Some have a `.kind`, R's class for them (`"mieco_invalid_distances"`), and the `.samples` they are about |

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
| a DataFrame elsewhere (`data=`) | a data frame. Categorical columns are factors, ordered or not; text, bool, integers and floats as above; dates are an error |
| a SciPy sparse matrix or array | the Matrix package's `dgCMatrix` |
| a `mieco.Result` | itself, history included |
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
