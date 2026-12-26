# Plots from the core: the display list

**Status:** the design (2026-12-26), written before any code; "As built" at
the end says what came of it. Roadmap C of [core_library.md](core_library.md)
("Plots", "What lies ahead"). Read [core_call.md](core_call.md) for nodes and
[facets.md](facets.md) for the panels of split results.

The core lays a figure out and gives a **display list**: a node that says
what to draw, where, in what style. A binding replays it with its own
graphics (R: base `graphics`; Python: matplotlib), and the core writes it as
SVG itself. The layout is made once, in C, so the three draw one figure.


## Survey (2026-12-26)

11,563 lines in `R/plot*.r`, and drawing functions in 45 other files of
`R/`. 43 `plot_*()` names (`PLOT_NAMES`) draw 78 kinds of result
(`MIECO_PLOTS`); beside them `plot_composition()`, `plot_abundance()`,
`plot_tree()`, `plot_ternary()`, `plot_euler()`, `plot_upset()`,
`plot_coda_dendrogram()`.

Three layers are shared, and are where most of the difficulty is:

| Shared | Lines | What it does | Text is measured |
|:--|--:|:--|:--|
| `plot_layout.r` | 493 | margins sized to titles and labels (`plot_frame()`), wrapping, category labels level / on two lines / at 45 or 90 degrees, captions | 69 places |
| `plot.r` | 400 | `plot_do()` (runs a base function inside that frame), labels that clear each other (`plot_place_labels()`), legends outside the plot, palettes | 26 |
| `plot_panels.r` | 455 | a panel per level of a `split`: three measuring passes, shared axes, one legend | 3, and all of the above |
| `plot_overlays.r` | 309 | ellipses, hulls, spiders | none |

The families, by what they draw (P points, L lines, G polygons, R
rectangles, S segments, A arrows, T text, X axes, I image, N legend;
"split": how a split result is drawn):

| Family | Where | Marks | High-level calls to take apart | Measures text | Split |
|:--|:--|:--|:--|:--|:--|
| **Ordination scatter** (28 methods, `procrustes_test`, `coinertia`, DIABLO's blocks) | `plot_ord.r`, `plot_overlays.r` | P G S A T X N | `plot.default` | labels, margins | panels, free axes |
| Other scatters (volcano, MA, occurrence, neutral, alpha against a number, distance decay, dispersion, cohesion, `envfit`, `ord_surface`) | `plot_da.r`, `plot_tables.r`, `plot_alpha.r`, 9 more | P L G S T X N, contours | `plot.default`, `contour` | labels, margins | panels, shared axes |
| Curves (rarefaction, accumulation, Hill, GAM, power, ROC, PR, cv, path, PRC, correlograms) | 14 files | L G S P X N | `plot.default`, `matplot` | margins | panels; ROC, PR one figure |
| Bars (composition, tests, importance, LEfSe, sources, assembly) | `composition_barplot.r` (layout in C), `plot_tests.r`, 8 more | R S T X N | `barplot` | margins, group brackets | panels |
| Boxes and strips | `plot_alpha.r`, `longitudinal.r`, `plot_log_ratio.r`, 5 more | R S P T X | `boxplot`, `bxp` | margins, brackets, letters | panels |
| Dot charts, forests, ranks, signatures | `plot_rank.r`, `plot_tables.r`, `coda_lasso.r`, 7 more | P S T X | `dotchart` | rows, margins | one figure |
| Histograms (null distributions) | `plot_tests.r`, `decontam.r` | R S T X | `hist` | margins | panels |
| Heat maps, with dendrograms, tracks, keys | `abundance_heatmap.r`, `plot_dist.r`, `plot_heatmap.r`, `halla.r`, `cross_assoc.r`, 6 more | I R S T X | `image`, `plot.dendrogram` | row and column names, cell values | none |
| Trees | `plot_tree.r` (layout in C) | S G L P T | none | tip labels, rings | none |
| Diagrams: Venn and Euler (layout in C), UpSet, circos, networks, ternary (hexagons in C), dendrogram of balances | 7 files | G S P T R | none | labels | none |

**Device state.** 220 calls of `par()` and `layout()`: margins (`mai`),
the figure's size (`fin`, `din`, `pin`), type (`cex`, `csi`, `cin`), the
user's settings (`las`, `mgp`, `cex.axis`, `font.main`, `col.lab`, ...), the
coordinates (`usr`). 22 files measure text. 14 plots divide the page
themselves.

**Colour.** `plot_palette()` (Okabe-Ito to 8 groups, `hcl.colors()`'s
"Dark 3" beyond), 43 gradients by name (`palettes.r`; five of them
`hcl.colors()`'s), `colorRampPalette()`, `adjustcolor()`.

**What a user passes through** (`...`, to `plot.default()` and the like).
In the guides, the articles and the tests: `main` 92, `col` 91, `type`,
`axes`, `sub` 30, `pch` 18, `caption` 18, `xlab` 15, `cex` 10, `ylab` 9,
`xaxt` 9, `las`, `ann`, `xlim`, `ylim`, `asp`, `lwd` 3 to 5 each, `family`,
`yaxt` 2, `bg`, `cex.main` 1; `mgp`, `bty`, `fg` never.

**What the guides rely on.** `par(mfrow)` before mieco's plots: 4
documents. `plot(fit, add = TRUE)` of `envfit()` and `ord_surface()` over an
ordination: 7 places, and the help. Base graphics added to a mieco plot
(`abline()`, `points()`): none; the `abline()` calls of the articles are over
plots of their own.

**How plots are tested.** On a null device: that they run, return `x`, leave
the random numbers alone; the texts by reading `recordPlot()`'s calls (45
files, by the position of an argument of `C_text`); layouts by the numbers
of the helpers. No fixture is a picture.


## The node

Plain lists, numbers and text (`mi_node`), so R has a list, Python a
`Node`, and a result file can hold it without new code. **Sizes are inches;
colours are `"#RRGGBB"` or `"#RRGGBBAA"`, and a missing string is no colour.**

```
figure            class "mieco_figure"
  version         1
  width, height   the size it was laid out for, in inches
  pointsize       type of size 1, in points (12)
  title           its title as plain text, for screen readers
  background      a colour, or missing
  panels          a list of panels, in the order to draw them
  marks           marks of the page (a split figure's title, legend, ...)

panel
  name            the level it shows, or ""
  cell            left, bottom, right, top: fractions of the page
  margins         bottom, left, top, right, in inches, inside the cell
  text_size       what sizes of type in it are multiplied by
  x_limits, y_limits   the data's range, in data units
  aspect          units of y as long as one of x, or missing: free
  window          x0, x1, y0, y1: what the plot region spans, in data units
                  (the limits with 4% more, widened for `aspect`)
  marks           a list of marks, in the order to draw them

mark
  type            points, lines, polygon, rect, segments, text, axis, frame
  role            what it is of the figure: "samples", "ellipse", "title", ...
  units           "data": the panel's window; "inches": from the lower left
                  corner of the panel's cell (or of the page)
  clip            TRUE: nothing outside the plot region
  ...             by type, below
```

| Type | Has |
|:--|:--|
| `points` | `x`, `y`; `shape` (0 to 25 as `pch` numbers them, or a character's code point), `size`, `color`, `fill`, `width` |
| `lines` | `x`, `y` (a missing one ends a line and begins another), `color`, `width`, `dash` |
| `polygon` | the same, closed; `fill` |
| `rect` | `x`, `y`, `x1`, `y1`; `color`, `fill`, `width` |
| `segments` | `x`, `y`, `x1`, `y1`; `color`, `width`, `dash`; `head` (an arrow's, in inches), `head_angle`, `ends` |
| `text` | `x`, `y`, `label` (lines by `\n`), `size`, `font` (1 plain, 2 bold, 3 italic, 4 both), `color`; `h`, `v` (0 to 1: left to right, bottom to top; `v` missing: centred on the letters), `angle`; `halo` (a colour) with `halo_width` |
| `axis` | `side` (1 to 4: below, left, above, right), `at`, `labels` (`""`: a tick alone), `perpendicular`, `size`, `font`, `color`, `line_color`, `tick`, `gap` (inches out to the labels) |
| `frame` | the box round the plot region: `color`, `width` |

- **Styles are values or vectors**: one for all, or one per item. `h`, `v`,
  `angle` and `halo` are one per mark. Widths are multiples of 1/96 inch, as
  `lwd` is. `dash` is `solid`, `dashed`, `dotted`, `dotdash`, `longdash` or
  `twodash`.
- **Legends and other guides are marks** (points, rectangles, segments and
  text with the role `legend`), placed by the core. A binding needs no legend
  of its own, and the three can't differ in theirs.
- **Clipping** is by mark: data is clipped, text is not.
- **Facets** are panels, each with its cell, margins and window; what they
  share (title, caption, axis titles, legend) are marks of the page.
- **`role`** is what a user restyles or a test counts by; SVG has it as a
  class.
- A type that a family needs later (`image`, for heat maps) is one more row
  here, one function in each of the three replays.


## The layout, and where text is measured

A plot's arguments go to the core with the **device**: its size, the size of
type, and the settings that R's `par()` has. The core works in inches and
asks for the width of a string through one callback, which a binding sets as
it does the hooks of `mieco_core.h`:

```c
typedef struct {
  // The device's numbers, asked for once the arguments have been checked
  // (R opens its figure then, so that a mistake leaves no empty page).
  void (*open)(double *numbers);
  // Widths in inches of n strings at `size` points, of face `font`.
  void (*width)(const char *const *s, int n, double size, int font, double *out);
} mi_plot_hooks_t;
```

Without one (the C program, Python without matplotlib, tests), widths come
from **tables of one font, compiled in**: Arimo 1.31, regular and bold, the
release of Chromium OS, which is Apache-2.0 (its name table says so; the
later ones are OFL, whose terms for derived works would be an open question).
Its widths are those of Arial, Helvetica and Liberation Sans, so a figure
measured with them fits whichever of these a viewer has, and is the layout
that R's own `pdf()` gives. Bold and plain are enough: italics are as wide.

**Size.** A figure is laid out for one size, and says which. Margins and
type stay as they are when a window is resized; what is in data units moves
with the axes. That is what R's figures did before (`plot.window(asp = 1)` is
run again on a resize, the margins are not), so nothing is lost. To lay it
out again, plot again. *Rejected:* `recordGraphics()` around the call of the
core, which would lay out again on every resize: labels would jump, `par()`
is changed from inside the replay, and R's help warns package authors off it.

**Ticks** are the core's: steps of 1, 2 or 5 times a power of 10 (Heckbert
1990). Where one step gives way to the next is a choice; to keep R's figures
as they were, it is R's, found from the outputs of `axTicks()` and `pretty()`
by bisection (R 3.6, 4.3 and 4.5 agree; the source was not read). For a range
of w and n intervals wanted, with c = w / n in units of its power of 10:

| | step 1 below | step 2 below | step 5 below |
|:--|--:|--:|--:|
| an axis (ticks within the range) | 14/9 | 28/9 | 70/9 |
| `pretty()` (ticks around it) | 1.4 | 2.8 | 7 |


## What users keep and what they lose

**Kept:** `par(mfrow)`, `layout()` and `par(mar)`, `par(cex)`, `las`, `mgp`
and the rest set before a plot; every argument in the table of `...` above;
drawing over a plot afterwards with base graphics, since the replay leaves the
data's coordinates current; `add = TRUE` of `envfit()` and `ord_surface()`.
Arguments that only R's devices know (`family`, `bty`, `tck`, `tcl`, `mgp`,
`fg`) go to the base function that draws the mark, as before.

**Lost**, when the old code goes: `type` other than `"p"` and `"n"`, and
`log`, for an ordination (both are accidents of passing `...` to
`plot.default()`); colours in `recordPlot()` are hexadecimal, not names.

**New:** the display list itself. `role` and the styles are data, so a figure
can be restyled or taken apart where before it was a picture.


## Rejected

- **A grammar, as Vega-Lite has** (data, encodings, scales; the renderer lays
  out). Every binding would then need the renderer: labels that clear each
  other, margins from text, category labels that turn. That is the code we
  want once. It would also be a language to define and document.
- **SVG as the interchange.** Each binding would need a parser and a
  rasteriser, `par(mfrow)` and drawing over a plot would end, and a font
  would be fixed. It stays an output.
- **R's `grid`**, which the roadmap named. A base figure and a grid one don't
  share a page: `par(mfrow)`, `layout()` and adding to a plot would stop
  working for the families moved, while the others still are base.
- **Everything in inches, no data units.** Simpler to replay, but the axes of
  a binding (zooming in matplotlib, `abline()` in R) would mean nothing.
- **Callbacks that draw** (the core calls `polygon()`, `text()`, ... as R's
  device interface does). No node to store, test, or write as SVG.
