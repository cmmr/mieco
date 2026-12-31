# Where the field installs and runs tools

**Status:** built and tested in this repository (2026-12-26). **Nothing is published.** Part of
[core_library.md](core_library.md), "Where the field installs and runs tools" and "What lies
ahead", D and E. What a person does to publish is under each heading, in order.

**The owner's decisions** (2026-12-26) are in the files: one conda package, `mieco`, with the program and the Python package, as
`pip install mieco` gives them (R is `mieco` on CRAN and `r-mieco` on conda; the plugin is `q2-mieco`; the program is always
`mieco`); the Galaxy tools are published from here, on the owner's own account, and offered to IUC later; every nf-core module
is in the repository; QIIME 2 has every action that has types, and a type of mieco's own for differential abundance.

| | Where | Made by |
|:--|:--|:--|
| The Python package | `python/`, `pyproject.toml` | `data-raw/bindings/python_functions.py` writes `python/mieco/_functions/` |
| Bioconda's recipe, of one package | `conda/` | by hand; `conda/recipe.py` makes it ready to build |
| Galaxy tools | `galaxy/` | `data-raw/bindings/galaxy_tools.py` |
| nf-core's modules | `nf-core/` | `data-raw/bindings/nfcore_modules.py`; the snapshots by nf-test |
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
Rscript data-raw/schema_json.r                     # as before: the schema of the bindings,
Rscript data-raw/cli_schema.r                      # and the C program's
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

`conda/mieco/meta.yaml` is what goes to `bioconda/bioconda-recipes`, as `recipes/mieco/`: **one package, `mieco`**, which is the wheel
installed: the program `mieco` and the Python package. It needs Python and NumPy, so a container of it has
both, which the program alone would not: what it costs that conda and pip do the same. conda builds it once for each Python.

`conda/recipe.py --out <folder>` makes the recipe ready to build of the tree as it is: a tarball like GitHub's, and its checksum.
`.github/workflows/conda.yaml` does so on Linux and macOS, both architectures, builds the package with conda-forge's compilers
and pins, runs its tests, and installs it.

- The recipe's tests: the program computes distances, a PERMANOVA and a figure; and the Python package's own tests.
- **`r-mieco`** comes to conda-forge from CRAN, by `conda-forge/staged-recipes` (`grayskull cran mieco` or `conda skeleton cran`), and
  is not built here. It has `exec/mieco` inside the package and no command on the path, so the three go together.

**To publish**, after a release `v0.1.0` on GitHub:

1. `python3 conda/recipe.py --release v0.1.0 --out recipe` downloads the tarball and writes its checksum.
2. Fork `bioconda/bioconda-recipes`, copy `recipe/` to `recipes/mieco/`, open a pull request. Its checks build and lint it;
   ask `@BiocondaBot please add label` when they pass. A reviewer merges.
3. BioContainers makes `quay.io/biocontainers/mieco:0.1.0--py312<hash>_0` within a day (one for each Python): Galaxy and nf-core use it.
4. Later versions are found by bioconda's bot, which opens the pull requests itself.


## 3. Galaxy

A tool for **each function** ("mieco permanova"), 203 of them, but

- the 91 metrics are two tools with a choice, `alpha_div` and `beta_div`, each metric with its own options;
- functions that only run another by its name (`da_test()`, `dist_ord()`, ...) have none: their methods are tools;
- `convert` and `predict` are written by hand, in the generator: neither is a function. `predict` asks which function fitted the
  model, and shows the options of that kind. Its test reads `galaxy/test-data/model.moxi`, a small forest (`INPUTS` of `calls.py`).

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
| the result | its table always; the other tables, the moxi file and the figure (SVG, PDF or PNG, by a choice) when asked for |
| a function that draws a table (`returns$figure`: `plot_composition()`, `plot_abundance()`, `plot_ternary()`, `plot_frequency()`, `coda_dendrogram()`) | the figure first, then the table that is drawn, both always; the moxi file when asked for. A section "Figure": format, a PNG's dpi, width, height, title. A figure of panels (`split`) also takes `panels`, `max_panels` and `shared_axes` |

Only what differs from a default is put on the command line, since a function can refuse an argument that has no use.
What has no place in a form (`pairs`, matrices of patterns) is named in the tool's help.

**To publish:**

From this repository, on the owner's own account of the Tool Shed; there is no review.

1. Bioconda first: each tool names the package `mieco` at the tool's version, and Galaxy installs it from there.
2. Make a user at toolshed.g2.bx.psu.edu, and one at testtoolshed.g2.bx.psu.edu to try it (User, Register), and take an API key of each
   (User, API Keys). **The user's public name must be `owner:` of `galaxy/.shed.yml`**, which says `dansmith01`, as on GitHub: if it
   is another, change `OWNER` in `data-raw/bindings/galaxy_tools.py` and run that.
3. `pip install planemo`; `planemo config_init`, and put the two keys in `~/.planemo.yml`, under `sheds:`. (Or give `--shed_key`.)
4. `cd galaxy`, `planemo shed_lint --tools --ensure_metadata .` (no account needed), and look at what would go up:
   `planemo shed_build .`
5. On the test shed: `planemo shed_create --shed_target testtoolshed .` makes the 206 repositories (one a tool, and `suite_mieco`, which
   installs all) and puts the files up. Install one from there in a Galaxy of your own.
6. The same with `--shed_target toolshed`.
7. A change of a tool, later: raise `REVISION` in the generator (or mieco's version), run it, commit, and
   `planemo shed_update --shed_target toolshed --check_diff .`, which updates the repositories that changed.
8. An administrator of a Galaxy server then finds `suite_mieco` of the owner in its Tool Shed panel. usegalaxy.eu installs a suite on request: a pull request to `usegalaxy-eu/usegalaxy-eu-tools`.
9. **IUC, later**, once the tools have settled: a chosen set (about 20: the list of `wrappers.yaml` and the common tests) as `tools/mieco/`
   in `galaxyproject/tools-iuc`, with `owner: iuc`. Most servers install from IUC, which tests its tools on each release of Galaxy. A
   tool there is another tool to Galaxy than the owner's of the same name, since the owner is part of its id: histories and workflows
   keep to the one they were made with.
10. Worth a pull request to Galaxy itself: a datatype `moxi` (a sniffer of its first 8 bytes).


## 4. nf-core

`nf-core/` has the layout of `nf-core/modules`, with **all 202 modules**, one a function but for the metrics, and `predict`: `main.nf`, `meta.yml`,
`environment.yml`, tests and their snapshot, and the files that the tests read. `nfcore_modules.py` writes them (`--check`: none is
stale, none is left over), but for the snapshots, which are nf-test's: after a new module, or a change of a result's columns,
`cd nf-core && nf-test test modules/nf-core/mieco/<name> --update-snapshot` with the program on the path.
`nfcore_modules.py --out <folder> <function> ...` writes some of them, with their snapshots, for a pull request. The names
have no underscore, as nf-core asks: `mieco/alphadiv`.

They can be used from here without nf-core's approval: copied into a pipeline's `modules/local/`.

By nf-core's rules: files and what a command can't do without are inputs (`val groups`); everything else is
`task.ext.args`. A file that a command can do without (metadata, a tree, `alpha_power()`'s pilot study) can be `[]`. Other tables (`--part pairwise ${prefix}.pairwise.tsv`) and a figure
(`--plot ${prefix}.svg`, `.pdf` or `.png`: an output for each format) are optional outputs, asked for in `ext.args`.
Of a function that draws a table (`plotcomposition`) the figure is the first output, `figure`, and always there: an SVG, or what
`--plot.format pdf` or `png` in `ext.args` says; `--plot.dpi`, `--plot.width` and `--plot.height` go there too.

**To publish:**

1. Bioconda first. Then put the container's build (from quay.io) into `BUILD` of the generator.
2. A pull request to `nf-core/test-datasets`, branch `modules`: `test-data/mieco/` as `data/mieco/`.
3. A fork of `nf-core/modules`; `nfcore_modules.py --out <it> permanova` (`alphadiv`, `betadiv`, `permanova`, `pcoa` and `ancombc` first:
   what nf-core/ampliseq has by QIIME 2 now), without the files around the module that are there already
   (`nf-test.config`, `.nf-core.yml`, `tests/config`, `test-data`); `nf-core modules lint mieco/permanova`;
   `nf-core modules test mieco/permanova` (writes the snapshot); a pull request with one or a few modules at a time.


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
| a rank of the taxonomy (`feature_groups` of the figures) | `FeatureData[Taxonomy]`, and `Str`, the rank's name; the core takes the lineages apart, as a BIOM table's |
| tables | `FeatureTable[Frequency, Normalized, Composition, Balance, PercentileNormalized]`, by the function |
| differential abundance | `FeatureData[MiecoDifferential]`, below |
| a figure of a table (`plot_composition()` and the other four) | a visualization: the figure (SVG in the page; SVG, PDF and PNG to download), the table drawn, the moxi file |
| anything else | a visualization: tables, figure, the moxi file |

**The five that draw a table** (by the owner's decision, 2026-12-31) take what the others leave out: `clust`, columns by
their names (`annotations`), `none` for no legend and `all` for every label, colours and parts by name
(`--p-col Other=black`), and the page's `width` and `height`. The schema's text is replaced (`SAYS`) where it is of
what only R takes. Not there: `main` and the other graphical parameters, `basis` of `coda_dendrogram()` (a matrix), and names
of features for `n_features` of `plot_abundance()`, a number here.

**`FeatureData[MiecoDifferential]`** (`q2_mieco/_types.py`) keeps a whole result, since QIIME 2's `FeatureData[Differential]` takes numbers
alone and a row per feature. The artifact holds `differentials.tsv`, the table with every column, text included, for people and other
programs, and `result.moxi`, the whole result (other tables, settings, the call), which is what the plugin reads back. It
can be viewed as a `mieco.Result`, a data frame (every column in its own type), and QIIME 2's `Metadata` (a row per feature, columns
`dietfibre: log_fc`, text kept): so `qiime metadata tabulate` and `feature-table filter-features` take it as it is. The action
`to-differential`, and a transformer to that type's format, make a `FeatureData[Differential]` of it. **That loses** the columns of
text (`reason`, `pattern`), the other tables and the settings; `reject` becomes 1 and 0. (The name `DifferentialAbundance` is
taken by q2-composition.)

Left out, each with its reason (`q2_mieco._actions.left_out()`): what takes a result of mieco's own (networks, post-hoc tests of
ANCOM-BC), two tables, sets of variables, or gives associations between features.

An action's description says which plugin's method it follows where mieco's was ported from one (q2-longitudinal, q2-feature-table,
q2-sample-classifier, q2-boots, q2-perc-norm), and which actions of QIIME 2 do the same otherwise.

**To publish:**

1. `mieco` on PyPI or conda first.
2. QIIME 2's library (library.qiime2.org) lists plugins from their repositories: it asks for a file with the environment
   per QIIME 2 release, so that `conda env create` works. Announce it on forum.qiime2.org, "Community Contributions".
3. PyPI: `q2-mieco` is free; `uv build q2 && uvx twine upload q2/dist/*`. It can't name QIIME 2 as a dependency, which isn't there.


## What was run (2026-12-26)

Here, on Linux x86-64:

| | |
|:--|:--|
| Python | sdist (5.5 MB), the wheel from it (6.8 MB), and `python/tests` from the installed wheel, Python 3.9 and 3.14, with and without pandas and SciPy. `auditwheel` keeps the program in the wheel, abi3audit is content |
| Types, reference | mypy on `python/tests/typing_sample.py`: no issues; `python/docs/make.py`: 12 pages |
| Conda | conda-build with conda-forge's pins and Python 3.12: the one package built (6.2 MB) and its tests passed (the program's commands; the Python package's, 2,507 passed, 2 skipped), then installed into a new environment, the program and `import mieco` both. bioconda-utils 6.1.1, `lint`: "All checks OK" |
| Galaxy | planemo. `planemo lint`: 192 tools without an error; one warning, `valencia` has no test. `planemo shed_build` makes 193 repositories. `planemo test` in Galaxy 26.0 of the 187 tools there were then, and of the 5 since, with the program on the path in place of bioconda's: all passed. Not `shed_lint`: the Tool Shed couldn't be reached from here |
| nf-core | Nextflow 26.10.9, nf-test 0.9.5, with the program on the path: all 190 modules, their tests and stubs, passed, which made the snapshots. (23 had never been run and failed at first: files that a command can do without were no inputs, and lists of features one word. The generator is mended.) nf-core/tools 4.2.2, `modules lint` of all: no failure but one each, that bioconda hasn't the package |
| QIIME 2 | 2026.10, tiny distribution, with the conda package above: 151 tests passed, 2 skipped: every action runs on the example study but `valencia` and `decontam_not`; the new type is saved, read, exported, imported, shown as metadata, and made a `FeatureData[Differential]` with `qiime` itself |

On GitHub (runs of 1a5a7519 and b4daed50): wheels for Linux (x86-64, aarch64), macOS (both) and Windows are built and pass their tests;
the recipe with its two packages of then was built and tested on Linux (both) and macOS on Intel; the Galaxy tools, `permanova` of nf-core and the
QIIME 2 plugin passed. macOS on arm64 for conda was never run: no runner was free ("The job was not acquired by Runner").

**Not run:** the workflows as changed since (one conda package, eight nf-core modules); containers (there are none before bioconda has
the package); older QIIME 2 releases; the amplicon distribution, whose q2-diversity could be compared action by action.


**The five that draw a table** (2026-12-31, by the owner's decision): `planemo lint` and `planemo test` (Galaxy 26.0) of the five tools, and nf-test
(Nextflow 26.10.9, nf-test 0.9.5) of the five modules, with the program on the path: all passed. *Not run:* the other tools and modules (their files
did not change, but for the help of six tools); `modules lint`; containers.

**The same five in QIIME 2** (2026-12-31): 2026.10, tiny distribution, with `mieco` and `q2-mieco` installed by `pip` as the workflow does: 168
tests passed, 2 skipped (`valencia` and `decontam_not`, as before); 145 of mieco's functions are actions, 140 before. Each of the five was run by
`qiime mieco` on the example study, and its `.qzv` opened: the page has the figure and the table. *Not run:* the amplicon distribution; older releases.


## Decisions for the owner

Decided on 2026-12-26: the names, the program in the wheel, a Galaxy tool a function, the tools' owner, all nf-core modules, all
QIIME 2 actions, a type for differential abundance (above). Open:

1. **The account on the Tool Shed.** The files say `dansmith01`, as on GitHub. *Take that name when registering*, or change `OWNER`
   in the generator first: the owner is part of each tool's id, and can't be changed after.
2. **Which nf-core modules to offer first.** *`alphadiv`, `betadiv`, `permanova`, `pcoa`, `ancombc`.*


## Found on the way, not mended

- What `q2/` says of QIIME 2's own actions ("see also q2-diversity's pcoa") is from their documentation as known, not compared here.


## Not built

- A job that publishes. Each step above is a person's, until the owner says otherwise.
- Wheels for musl (Alpine) and for 32 bits; free-threaded Python (no stable ABI: `pip` compiles it).
- `Phylogeny[Rooted]` as a result (`root_midpoint()`), `SampleData[ClusterLabels]`-like types for community types, and pipelines.
- `qiime mieco decontam-not`, and `--p-neg` of `decontam` and `plot-frequency`: QIIME 2's metadata has no column of true and false.
- Taxonomies elsewhere in the plugin: `count_rollup()` and `lefse(taxonomy = )` could take the `FeatureData[Taxonomy]` that the figures take. And
  columns named by `given` or `trend`, which the other actions leave out.
