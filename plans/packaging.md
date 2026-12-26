# Where the field installs and runs tools

**Status:** built and tested in this repository (2026-12-26). **Nothing is published.** Part of
[core_library.md](core_library.md), "Where the field installs and runs tools" and "What lies
ahead", D and E. What a person does to publish is under each heading, in order.

| | Where | Made by |
|:--|:--|:--|
| The Python package | `python/`, `pyproject.toml` | `data-raw/bindings/python_functions.py` writes `python/mieco/_functions/` |
| Bioconda's recipe, for the program and the Python package | `conda/` | by hand; `conda/recipe.py` makes it ready to build |
| Galaxy tools | `galaxy/` | `data-raw/bindings/galaxy_tools.py` |
| nf-core's module | `nf-core/` | `data-raw/bindings/nfcore_modules.py`, which writes the others too |
| The QIIME 2 plugin | `q2/` | itself, from the schema, when it is loaded |


## One description, five wrappers

`data-raw/bindings/` is Python alone, needs nothing installed, and runs no R:

| File | |
|:--|:--|
| `common.py` | reads `inst/schema/schema.json`, `man/*.Rd` (a reader of Rd of its own), `R/topics.r`, `R/references.r`, and from `src/cli/schema_data.c` which functions are native |
| `calls.py` | **one small call of every native function**, on one study. The examples in Python's help, the tests of the Galaxy tools, of the nf-core modules and of the QIIME 2 actions are all these calls |
| `example_study.py` | makes the study up: 36 samples (12 people, two diets, three visits), 30 genera, lineages, a tree; `python/mieco/example.moxi` and `galaxy/test-data/` |
| `test_inputs.py` | the results that some calls are given (distances, a fit, a network), by the C program |
| `python_functions.py`, `galaxy_tools.py`, `nfcore_modules.py` | the generators; each has `--check`, which writes nothing and fails if a file is stale |

**After a change of the schema, of a help page, or of which functions are native:**

```
Rscript data-raw/cli_schema.r                      # as before: the C program's schema
python3 data-raw/bindings/python_functions.py
python3 data-raw/bindings/galaxy_tools.py
python3 data-raw/bindings/nfcore_modules.py
```

A function that becomes native needs a row of `calls.py` only when its call can't be told from its
required arguments. What fails while something is stale: `python/tests/test_functions.py`, and the job
"generated" of `.github/workflows/wrappers.yaml`.

They are in Python and not in R because they are run where there is no R (the wrappers'
workflow), and by the people who will keep these wrappers.


## 1. The Python package

- **Functions are real source**, not made at import: `_functions/<topic>.py`, one `def` each with types, defaults
  and a docstring in NumPy's layout, under a decorator that runs the core. So editors, type checkers and
  documentation tools see them, and `import mieco` no longer reads the schema (0.05 s after NumPy's).
  The help has R's description and value in Python's words, the limits, the references, and an example.
- **Types**: `py.typed`, and aliases (`Counts`, `Metadata`, `Samples`, ...) in `_types.py`. A choice is a `Literal`; a
  method of a registry is `str`, as its aliases are taken too. A default that the core works out is shown as
  `<default>`; to give that object is to give nothing.
- **Results**: `to_frame(part=)` has every table that `as.data.frame()` has in R, `to_dict()` the same without pandas,
  `parts` their names. They come from the core as nodes (`.result_table`, `src/core/result_table.c`), so numbers are
  not read back from text. `to_sparse()`, `to_newick()`; a sparse result's `.values` is a SciPy array.
- **`Dataset(samples=, features=)`** names a table that has no names (SciPy, AnnData), which closes open decision 1 of
  [core_call.md](core_call.md), "Python, as built". A study can be a block of `diablo()`.
- **The command `mieco` in the wheel is the C program**, built by the same CMake project. It shadows nothing: it is the same
  program. `-C cmake.define.MIECO_CLI=OFF` leaves it out. Cost: a wheel of 6.8 MB, of which it is about 3.
- **The version** is DESCRIPTION's, for the wheel, `mieco.__version__`, the core and the program; tests compare the four.
- **Documentation**: [python/README.md](../python/README.md) is the guide, whose code a test runs;
  `python/docs/make.py` writes the reference with pdoc (the lightest that reads NumPy's layout and types), a page
  per topic. An artifact of the workflow; no site is set up.

**Proven here** (Linux x86-64): sdist, wheel from the sdist, and the tests from the installed wheel: see "What was run".
**Not run here:** wheels for macOS, Windows and aarch64. `python.yaml` builds and tests all five; its Windows job passed on main
(run 51966088729: 2,056 passed) and is no longer allowed to fail.

**To publish**, once a version is tagged:

1. On PyPI, register the project with a trusted publisher (Account, Publishing, "Add a pending publisher"): project `mieco`,
   owner `cmmr`, repository `mieco`, workflow `python.yaml`, environment `pypi`. The name is free (2026-12-26).
2. Run "Python package" on the tag, download the artifacts `wheel-*` and `sdist` (6 files), and upload them first to
   TestPyPI and then to PyPI: `uvx twine upload dist/*`. Or let a job with `pypa/gh-action-pypi-publish` do it: not written, as
   it would be the first thing here that can publish.
3. `pip install mieco` in a clean environment; `mieco --version`.


## 2. Bioconda

`conda/mieco-split/meta.yaml` is what goes to `bioconda/bioconda-recipes`, as `recipes/mieco-split/`: one source tarball, two packages,
**`mieco`** (the C program) and **`python-mieco`** (the Python package, without the program).

`conda/recipe.py --out <folder>` makes the recipe ready to build of the tree as it is: a tarball like GitHub's, and its checksum.
`.github/workflows/conda.yaml` does so on Linux and macOS, both architectures, builds both packages with conda-forge's compilers
and pins, runs their tests, and installs them together.

- The recipe's test of the program computes distances, a PERMANOVA and a figure; that of the Python package is the package's own.
- **`r-mieco`** comes to conda-forge from CRAN, by `conda-forge/staged-recipes` (`grayskull cran mieco` or `conda skeleton cran`), and
  is not built here. It has `exec/mieco` inside the package and no command on the path, so the three go together.

**To publish**, after a release `v0.1.0` on GitHub:

1. `python3 conda/recipe.py --release v0.1.0 --out recipe` downloads the tarball and writes its checksum.
2. Fork `bioconda/bioconda-recipes`, copy `recipe/` to `recipes/mieco-split/`, open a pull request. Its checks build and lint it;
   ask `@BiocondaBot please add label` when they pass. A reviewer merges.
3. BioContainers makes `quay.io/biocontainers/mieco:0.1.0--<build>` within a day: Galaxy and nf-core use it.
4. Later versions are found by bioconda's bot, which opens the pull requests itself.


## 3. Galaxy

A tool for **each function** ("mieco permanova"), but

- the 91 metrics are two tools with a choice, `alpha_div` and `beta_div`, each metric with its own options;
- functions that only run another by its name (`da_test()`, `dist_ord()`, ...) have none: their methods are tools;
- `convert` is written by hand, in the generator.

Users find a method by its name in Galaxy's search, and a tool's form has one method's options and help. A tool
per family would be a form of nested choices (25 differential abundance methods with some 200 options).
QIIME 2's own Galaxy tools are one an action too.

How a form is made of the schema:

| Schema | Form |
|:--|:--|
| counts, distances, trees, results | files: `tabular`, `biom1`, `newick`; moxi files are `binary` (Galaxy has no datatype for them) |
| a column of the metadata | chosen from the table's header; or by name, where the metadata is in a moxi or BIOM file |
| a formula | text |
| choices, true or false, numbers with their limits, exclusive ones too | `select`, `boolean`, `integer`, `float` with `in_range` |
| an argument that only some choices use (`when`) | shown with those choices (`conditional`); where a condition is of files or columns, said in the help |
| several words | a text of a line each: names of taxa hold commas and spaces |
| `seed`, `tol`, ... | a closed section, "More options" |
| the result | its table always; the other tables, the moxi file and the figure (SVG, of ordinations) when asked for |

Only what differs from a default is put on the command line, since a function can refuse an argument that has no use.
What has no place in a form (`pairs`, matrices of patterns) is named in the tool's help.

**To publish:**

1. Bioconda first: each tool names the package `mieco` at the tool's version.
2. Either in `galaxyproject/tools-iuc`, as `tools/mieco/` (a pull request there; its reviewers publish), or by oneself: a user on
   toolshed.g2.bx.psu.edu, `owner:` in `.shed.yml` changed to it (in the generator), then
   `planemo shed_create --shed_target toolshed galaxy/` and `planemo shed_update ...`. Try `testtoolshed` first.
3. usegalaxy.eu installs a suite on request: a pull request to `usegalaxy-eu/usegalaxy-eu-tools`.
4. Worth a pull request to Galaxy itself: a datatype `moxi` (a sniffer of its first 8 bytes).


## 4. nf-core

`nf-core/` has the layout of `nf-core/modules`, with one module, `mieco/permanova`: `main.nf`, `meta.yml`, `environment.yml`, tests and
their snapshot. `nfcore_modules.py --out <folder> [--all | <function> ...]` writes any of the 184 others in that layout, with
the test's files. Its names have no underscore, as nf-core asks: `mieco/alphadiv`.

By nf-core's rules: files and what a command can't do without are inputs (`val groups`); everything else is
`task.ext.args`. Metadata and trees can be `[]`. Other tables (`--part pairwise ${prefix}.pairwise.tsv`) and a figure
(`--plot ${prefix}.svg`) are optional outputs, asked for in `ext.args`.

**To publish:**

1. Bioconda first. Then put the container's build (from quay.io) into `BUILD` of the generator.
2. A pull request to `nf-core/test-datasets`, branch `modules`: `test-data/mieco/` as `data/mieco/`.
3. A fork of `nf-core/modules`; `nfcore_modules.py --out <it> permanova`, without the files around the module that are there already
   (`nf-test.config`, `.nf-core.yml`, `tests/config`, `test-data`); `nf-core modules lint mieco/permanova`;
   `nf-core modules test mieco/permanova` (writes the snapshot); a pull request with one or a few modules at a time.
4. `authors:` in `meta.yml` is `@dansmith01`: check that this is the owner's name on GitHub.


## 5. QIIME 2

`q2/` is a distribution of its own, `q2-mieco`, of Python alone. When QIIME 2 loads it, it makes an action of
every function of mieco's whose arguments and result have types there, from the schema that the installed `mieco`
carries: so it can't be stale, and has no generated code.

| mieco | QIIME 2 |
|:--|:--|
| counts | `FeatureTable[Frequency]`, `[RelativeFrequency]` where the method takes proportions; sparse all the way |
| distances, alpha diversity, a tree | `DistanceMatrix`, `SampleData[AlphaDiversity]`, `Phylogeny[Rooted]` (names keep their `_`) |
| `data` and its columns | `Metadata`, and `Str` |
| ordinations | `PCoAResults` |
| tables | `FeatureTable[Frequency, Normalized, Composition, Balance, PercentileNormalized]`, by the function |
| differential abundance | `FeatureData[Differential]`: a row per feature, columns by covariate |
| anything else | a visualization: tables, figure, the moxi file |

Left out, each with its reason (`q2_mieco._actions.left_out()`): what takes a result of mieco's own (networks, post-hoc tests of
ANCOM-BC), two tables, sets of variables, or gives associations between features.

An action's description says which plugin's method it follows where mieco's was ported from one (q2-longitudinal, q2-feature-table,
q2-sample-classifier, q2-boots, q2-perc-norm), and which actions of QIIME 2 do the same otherwise.

**To publish:**

1. `mieco` on PyPI or conda first.
2. QIIME 2's library (library.qiime2.org) lists plugins from their repositories: it asks for a file with the environment
   per QIIME 2 release, so that `conda env create` works. Announce it on forum.qiime2.org, "Community Contributions".
3. PyPI: `q2-mieco` is free; `uv build q2 && uvx twine upload q2/dist/*`. It can't name QIIME 2 as a dependency, which isn't there.


## What was run (2026-12-26, Linux x86-64 alone)

| | |
|:--|:--|
| Python | sdist (5.5 MB), the wheel from it (6.8 MB), and `python/tests` from the installed wheel: Python 3.9 and 3.14, 2,392 passed, 1 skipped; without pandas and SciPy, 745 passed, 1,642 skipped. `auditwheel` keeps the program in the wheel, abi3audit is content |
| Types, reference | mypy on `python/tests/typing_sample.py`: no issues; `python/docs/make.py`: 12 pages |
| Conda | conda-build 26.11 with conda-forge's pins and Python 3.12: both packages built and tested (the program's commands; `python-mieco`: 2,390 passed, 3 skipped), then installed together. bioconda-utils' own linter (its master of today, but for the part that is conda-smithy's): "All checks OK" |
| Galaxy | planemo 0.75.48. `planemo lint`: 187 tools without an error; one warning, `valencia` has no test. `planemo test` in Galaxy 26.0, with the program on the path in place of bioconda's: every tool but `valencia`, 190 tests, all passed (one after a mend of the test itself) |
| nf-core | nf-core/tools 4.2.2, Nextflow 26.10.9, nf-test 0.9.5. `modules lint mieco/permanova`: 62 passed, 1 failed, which is that bioconda hasn't the package. nf-test, the worked module and twelve others (`pcoa`, `ancombc`, `alphadiv`, `betadiv`, `alphawilcoxon`, `dawilcoxon`, `varpart`, `firstdifferences`, `assocnetwork`, `rootmidpoint`, `diablo`, `rarefy`): all passed, run before the underscores were taken out of their names but for `rootmidpoint`, which was run again after; of ten modules linted, that one failure each, and a missing snapshot where the test had not been run yet |
| QIIME 2 | 2026.10, tiny distribution (the framework is called rachis there; `qiime2` still imports it): 138 tests passed, 2 skipped: every action runs on the example study but `valencia` and `decontam_not`; README's commands with `qiime` itself |

**Not run:** macOS, Windows and aarch64, for anything; the workflows `conda.yaml` and `wrappers.yaml`, nor `python.yaml` as changed
(actionlint finds nothing in them); containers (there are none before bioconda has the package); older QIIME 2 releases; the
amplicon distribution, whose q2-diversity could be compared action by action.


## Decisions for the owner

The code does what is recommended.

1. **Names on conda.** *`mieco` for the program and `python-mieco` for Python* (as `edlib` and `python-edlib`), with `r-mieco` from
   conda-forge. The other way, `mieco` for Python with the program in it, would put Python and NumPy into every container.
2. **Names on PyPI.** *`mieco` and `q2-mieco`*; both are free.
3. **The program in the wheel?** *Yes*: 2.9 MB for `pip install mieco` to be enough for a pipeline.
4. **Galaxy: a tool per function or per family?** *Per function, the metrics in two.*
5. **Who owns the Galaxy tools?** *Offer them to IUC (`owner: iuc`)*: they review, test on every release of Galaxy, and
   most servers install from them. They may want fewer at first: *start with 20* (the list of `wrappers.yaml` and the
   common tests), and add the others as asked.
6. **nf-core: which modules first?** *`alphadiv`, `betadiv`, `permanova`, `pcoa`, `ancombc`*: what nf-core/ampliseq has by QIIME 2 now.
7. **QIIME 2: which actions first?** *All that have types, as built.* They cost nothing more, and every one is tested. If a long
   `qiime mieco --help` is worse than a short one, a list in `_actions.functions()` cuts it.
8. **Tables in QIIME 2's `FeatureData[Differential]`** lose text (`reason`), and keep `reject` as 0 and 1. *Keep*: the type takes
   numbers alone, and it goes into `qiime metadata tabulate`.


## Found on the way, not mended

- The schema says that `q` of `alpha_div()` is used with the metric `hill` alone; `renyi`, `tsallis` and `hill_phylo` take it too
  (`mieco alpha_div --metric renyi --q 3` works). The Galaxy form goes by each metric's own arguments instead.
- With a study as `counts` and a column that its metadata doesn't have, the core says that `data` is not given, not that the
  column isn't there.
- What `q2/` says of QIIME 2's own actions ("see also q2-diversity's pcoa") is from their documentation as known, not compared here.


## Not built

- A job that publishes. Each step above is a person's, until the owner says otherwise.
- Wheels for musl (Alpine) and for 32 bits; free-threaded Python (no stable ABI: `pip` compiles it).
- `Phylogeny[Rooted]` as a result (`root_midpoint()`), `SampleData[ClusterLabels]`-like types for community types, and pipelines.
- `qiime mieco decontam-not`: QIIME 2's metadata has no column of true and false.
- [cli.md](cli.md), "What Galaxy and nf-core need", still has the recipe that installs the R package: this file replaces it.
