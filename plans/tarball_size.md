# The size of the CRAN tarball

**Correction, 2026-12-30:** CRAN's limit is 10,000,000 bytes, not the
5,000,000 this page was written against; read its figures with that in mind.

**Status:** measured 2026-12-25, and what needs no decision is done. CRAN
takes at most 5,000,000 bytes. **The tarball is 4,857,844 bytes** as
`data-raw/cran_tarball.sh` makes it, 142,156 under. That is not enough room for
what the roadmap adds: one decision of the owner's is needed ("What to decide").

**What had been overlooked:** the built vignettes. 4,890,302 bytes was the
tarball without them. With them it was 5,548,839 here, and about 5,690,000 on
GitHub (measured there: 5,848,394 at edceb98, less some 157,000 for
`inst/schema/`, which has gone since).

| | Bytes | Saved |
|:--|--:|--:|
| At 6963820, `R CMD build` with vignettes, here | 5,548,839 | |
| Zstandard's decoder without its comments | | 169,700 |
| The vignettes' figures as palettes of 256 colours | | 276,000 |
| The README's figure as a palette, the logo packed tighter | | 17,000 |
| (News, help and code of this work) | | -3,000 |
| `R CMD build`, now | 5,088,300 | |
| The same tar compressed again by zopfli | | 230,000 |
| **`sh data-raw/cran_tarball.sh`** | **4,857,844** | |

**A plain `R CMD build .` is still over**, by 88,300 bytes, and by some 365,000
where pngquant is not installed. A release is made with the script. It runs
`R CMD build` on the tracked files and compresses the result again; it leaves
nothing out. GitHub's job `tarball` runs it too, and fails at 5,000,000. **Its
number isn't known yet:** before, it was some 140,000 above the one here, all of
it in the two vignettes' HTML (790,383 and 330,430 bytes there, 663,130 and
257,022 here: another R, other fonts). Palettes should take most of that away
too; if none, it would pass by only some 5,000.


## Where the bytes are

Of the plain `R CMD build`, compressed.

| Part | Raw | Compressed | |
|:--|--:|--:|:--|
| `R/` code | 2,964,954 | 801,000 | of it plots 153,000, the schema 84,000, registries and references 68,000 (each with its comments) |
| `R/` roxygen comments | 2,354,000 | 758,000 | the text of `man/`, a second time |
| `R/` other comments | 790,000 | 257,000 | |
| `src/core/` | 4,323,000 | 1,191,000 | 206 C files, of 6 kB each on average |
| `man/*.Rd` | 3,830,000 | 1,005,000 | 392 pages; examples are 159,000 of it |
| `inst/doc/`, `vignettes/` | | 402,000 | |
| `src/r_*.c` and the rest of the glue | 685,000 | 151,000 | |
| `src/core/moxi/`, `src/moxi/` | 380,000 | 166,000 | the decoder 95,000, `moxi.c` 50,000, `moxi.h` 9,000 |
| `NEWS.md` | 287,000 | 102,000 | |
| `man/figures/` | 74,000 | 75,000 | the logo 65,000 |
| `inst/COPYRIGHTS` | 193,000 | 39,000 | |
| `src/core/geographiclib/` | 114,000 | 27,000 | |
| `tests/` (the cran tier) | 82,000 | 20,000 | |
| `data/` | 17,000 | 17,000 | the VALENCIA centroids, xz |

The largest C files, compressed: `rademu.c` 20,600, `ancombc.c` 19,700,
`assembly.c` 17,900, `mieco_core.h` 16,000, `random_forest.c` 15,900, `nmds.c`
15,800, `metagenomeseq.c` 15,300. Comments are 588,000 of all the C (licence
notices included, which must stay).

**The vignettes**, before and after:

| | HTML | Figures in it | Figures, before | after | The vignette's share of the tarball now |
|:--|--:|:--|--:|--:|--:|
| `ordination` | 663,130 | 15 PNG, 480 x 432 (one 672 x 480), 96 dpi | 412,000 | 195,600 | 242,000 |
| `stat_tests` | 257,022 | 8 PNG, 576 x 432, 96 dpi | 147,000 | 73,500 | 97,000 |
| `adiv`, `mieco`, `bdiv`, `performance` | 162,000 | none | | | 63,000 |

Base64 costs nothing once compressed. The rest of the HTML (113,000 raw in
`ordination`) is text, code and style, and compresses to a fifth.


## What was done

1. **The decoder of Zstandard without its comments**: 264,439 to 94,761 bytes.
   mieco already had the decoder alone (nothing in the package compresses;
   `moxi_lib.c` leaves moxi's writer out), but two thirds of the archive were
   comments, most of `zstd.h`'s 188 kB among them. `data-raw/sync_moxi.r` takes
   them out and puts a notice of the copyright and licence on top. The object
   code is the same to the byte (gcc, clang, MinGW-w64 and aarch64 gcc, at -O0
   and -O2). *The day mieco writes compressed moxi files it needs the
   compressor:* moxi's `zstd.c` has both, 2 MB raw; measure it without its
   comments first, or write blocks uncompressed.
2. **Figures of 256 colours.** R writes a PNG of up to 256 colours as a
   palette and of 257 as RGB, twice as large, and most of these had 260 to
   1,600 by their smoothed edges. The two vignettes ask knitr for pngquant,
   where it is installed. No difference can be seen.
3. **`man/figures/`**: the logo packed by zopflipng, with the same pixels; the
   README's figure (260 colours) as 256.
4. **`data-raw/cran_tarball.sh`**, and the job `tarball` runs it.

Tried, and not worth it:

| | The two vignettes, compressed |
|:--|--:|
| Before | 590,066 |
| **Palettes, 96 dpi (done)** | **317,027** |
| Palettes, 72 dpi | 243,833 |
| 64 colours, no dithering | 269,897 |
| No antialiasing | 290,367 |
| JPEG, quality 75 | 516,247 |
| 192 dpi | 647,718 |
| SVG | 757,418 |

72 dpi would save 73,000 more, but a figure has three quarters of its width on
the page, and the labels in one of six panels are then 7 pixels high. Fewer
colours show in the heatmaps' gradients. `--resave-data` saves nothing (the
data are compressed), nor does `--compact-vignettes`, which is for PDF.


## What can be saved, and its price

Measured on the unpacked tarball, each alone, before zopfli (which takes about
4% off each).

| | Saves | What it means |
|:--|--:|:--|
| **a. No roxygen comments in the tarball's `R/`** | **758,000** | The installed package is the same: code, help and size (compared: 3,031 objects and every help page). Who reads the source on CRAN reads the help in `man/`; the repository keeps it all. Ready: `sh data-raw/cran_tarball.sh --strip-roxygen`, 4,134,801 bytes |
| b. `ordination` to `vignettes/articles/` | 242,000 | A page on the website, a link from the vignette `mieco` |
| c. `stat_tests` too | 97,000 | the same (both: 337,000) |
| d. `NEWS.md`: a page for 0.1.0, the log in the repository | 93,000 | `NEWS.md` of 20 kB says what the package is; the 287 kB tell the changes between versions that nobody had. Due before the release anyway |
| e. Text in more than one help page | up to 169,000 | Paragraphs of 200 characters or more that stand in several pages (987,000 raw): "Input Types", "Splitting" and references above all. A link in their place, but a reader must then follow it |
| f. Arguments described alike in several pages | up to 60,000 | An Rd page must describe its arguments; only shorter shared texts would save |
| g. The logo with 256 colours | 47,000 | Its gradients change a little: the owner's to look at |
| h. `inst/COPYRIGHTS` | 5,000 | 15 of 67 licence texts are there twice; the rest is each licence's own text, and must stay (39,000 in all) |
| i. Comments of R that aren't roxygen | 257,000 | They are for who maintains the code. Not recommended |
| j. The example code of help pages | 159,000 | Not recommended |

**R code that native functions make redundant: 10,000 bytes, today.** 96 of
387 exports are native: 91 are metrics whose R function is a call of a few
lines (all 96 bodies: 28,000 raw, 3,700 compressed). What only they use are 98
objects, 20,000 raw, 6,600 compressed: `alpha_two_sample()` and
`alpha_kruskal_fit()` with their helpers in `alpha_tests.r` (11,500 raw), the
checks in `metric_values.r` (3,400), `dist_result()`. By file, raw: `beta_div.r` 13,100, `alpha_tests.r` 11,500,
`alpha_div.r` 8,300, `metric_values.r` 3,400, `vegdist_metrics.r` 3,000,
`schema_specs.r` 2,700, `beta_partition.r` 2,400, others below 1,500. (Counted
from the calls in the code: a name passed as text is not seen.) The rest of
those files is documentation, plots and what other functions share. Taking
them out needs R's functions to call `native_call()`, and then the parity
tests (`test-native_*.r`) have nothing to compare with: stored values of R's
results on their cases, made once before, take their place.


## PDF and PNG figures in the core (2026-12-30)

The limit is 10,000,000 bytes now (`data-raw/cran_tarball.sh`), not the 5,000,000 of the text above.

| | Before (d56cee27) | After | |
|:--|--:|--:|--:|
| `R CMD build`, with vignettes | 5,798,399 | 5,861,794 | +63,395 |
| `sh data-raw/cran_tarball.sh` | 5,536,075 | 5,596,188 | +60,113 |

42,000 of it are the font (`src/core/figure_font.c`), some 20,000 the writers. What the font would be in other forms is in
[core_plots.md](core_plots.md), "Figures as files". The Python sdist had both already, for the C program; in
the wheel the extension module has them too now, beside the program.


## What the roadmap adds

| | Compressed |
|:--|--:|
| moxi's BIOM files (`moxi_biom.c`, `.h`, as of today) | 23,000 |
| with the `moxi.c` and `moxi.h` they need (they have grown) | 45,000 |
| *Done, for scale:* the frame for data (factors, groups, splits, tables of results) | 63,000 |
| the second stage of the C program (metadata, moxi in the core) | 20,000 |
| random numbers | 12,000 |
| the noncentral distributions | 5,000 |

A family of functions made native (group B of `core_library.md`, eleven of
them) has cost 5,000 to 60,000 where it was measured. **An estimate, not a
measurement:** 200,000 to 400,000 for all of B, some of which comes back as R
bodies go. The display list for plots (C) comes on top.


## What to decide

1. **Leave the roxygen comments out of the CRAN tarball (a)?** Recommended.
   It is the only step that pays for the whole roadmap: 4,134,801 bytes, 865,000
   of room, and nothing that an R user sees is lost. Its price is that the
   tarball's `R/` is not the repository's, and that a release must be made by
   the script, which it must now anyway. To take it: make the option the default
   in `data-raw/cran_tarball.sh`.
2. **If not:** (b), (c) and (d) together, for 430,000. (d) alone doesn't give
   the 300,000 of room that is wanted.
3. (d) before the release, whatever the answer to 1.
