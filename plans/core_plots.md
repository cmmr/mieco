# Plots from the core: the display list

**Status:** designed and built for the first family, the ordination scatter
(2026-12-26), and then for [the families after it](#families-2-to-4-as-built). The design was written before any code; ["As built"](#as-built)
says what came of it, and ["The recipe"](#the-recipe-the-other-families) how the
other plots follow. Roadmap C of [core_library.md](core_library.md)
("Plots", "What lies ahead"). Read [core_call.md](core_call.md) for nodes and
[facets.md](facets.md) for the panels of split results.

The core lays a figure out and gives a **display list**: a node that says
what to draw, where, in what style. A binding replays it with its own
graphics (R: base `graphics`; Python: matplotlib), and the core writes it as
SVG itself. The layout is made once, in C, so the three draw one figure.


## Survey (2026-12-26)

11,563 lines in `R/plot*.r`, and drawing functions in 69 other files of
`R/`. 43 `plot_*()` names (`PLOT_NAMES`) draw 105 kinds of result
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
| **Ordination scatter** (29 methods, `procrustes_test`, `coinertia`, DIABLO's blocks) | `plot_ord.r`, `plot_overlays.r` | P G S A T X N | `plot.default` | labels, margins | panels, free axes |
| Other scatters (volcano, MA, occurrence, neutral, alpha against a number, distance decay, dispersion, cohesion, `envfit`, `ord_surface`) | `plot_da.r`, `plot_tables.r`, `plot_alpha.r`, 9 more | P L G S T X N, contours | `plot.default`, `contour` | labels, margins | panels, shared axes |
| Curves (rarefaction, accumulation, Hill, GAM, power, ROC, PR, cv, path, PRC, correlograms) | 14 files | L G S P X N | `plot.default`, `matplot` | margins | panels; ROC, PR one figure |
| Bars (composition, tests, importance, LEfSe, sources, assembly) | `composition_barplot.r` (layout in C), `plot_tests.r`, 8 more | R S T X N | `barplot` | margins, group brackets | panels |
| Boxes and strips | `plot_alpha.r`, `longitudinal.r`, `plot_log_ratio.r`, 5 more | R S P T X | `boxplot`, `bxp` | margins, brackets, letters | panels |
| Dot charts, forests, ranks, signatures | `plot_rank.r`, `plot_tables.r`, `coda_lasso.r`, 7 more | P S T X | `dotchart` | rows, margins | one figure |
| Histograms (null distributions) | `plot_tests.r`, `decontam.r` | R S T X | `hist` | margins | panels |
| Heat maps, with dendrograms, tracks, keys | `abundance_heatmap.r`, `plot_dist.r`, `plot_heatmap.r`, `halla.r`, `cross_assoc.r`, 6 more | I R S T X | `image`, `plot.dendrogram` | row and column names, cell values | none |
| Trees | `plot_tree.r` (layout in C) | S G L P T | none | tip labels, rings | none |
| Diagrams: Venn and Euler (layout in C), UpSet, circos, networks, ternary (hexagons in C), dendrogram of balances | 7 files | G S P T R | none | labels | none |

**Device state.** 313 calls of `par()` and `layout()`: margins (`mai`),
the figure's size (`fin`, `din`, `pin`), type (`cex`, `csi`, `cin`), the
user's settings (`las`, `mgp`, `cex.axis`, `font.main`, `col.lab`, ...), the
coordinates (`usr`). 33 files measure text, 26 of them with `strwidth()`,
`strheight()` or `grconvertX()` themselves. 14 plots divide the page
themselves.

**Colour.** `plot_palette()` (Okabe-Ito to 8 groups, `hcl.colors()`'s
"Dark 3" beyond), 34 gradients by name (`palettes.r`; five of them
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
the random numbers alone; the texts by reading `recordPlot()`'s calls (71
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
  log             the logarithmic axes: "", "x", "y" or "xy"
  own_margins     TRUE: the margins began as the device's own (par(mar))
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
| `segments` | `x`, `y`, `x1`, `y1`; `color`, `width`, `dash`; `cap` (`"butt"`: ends that don't stick out); `head` (an arrow's, in inches), `head_angle`, `ends` |
| `text` | (`markup` TRUE: parts of it are written `_{below}`, `^{above}` and `*slanted*`) `x`, `y`, `label` (lines by `\n`), `size`, `font` (1 plain, 2 bold, 3 italic, 4 both), `color`; `h`, `v` (0 to 1: left to right, bottom to top; `v` missing: centred on the letters), `angle`; `halo` (a colour) with `halo_width` |
| `axis` | `side` (1 to 4: below, left, above, right), `at`, `labels` (`""`: a tick alone), `perpendicular`, `size`, `font`, `color`, `line_color`, `tick`, `gap` (inches out to the labels) |
| `frame` | the box round the plot region: `color`, `width` |

- **Styles are values or vectors**: one for all, or one per item. `halo` is
  one per mark. Widths are multiples of 1/96 inch, as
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
Its widths are made to be those of Arial and Helvetica (Liberation Sans
too), so a figure measured with them fits whichever of these a viewer has, and
is the layout that R's own `pdf()` gives. Plain and bold are measured; italics
are taken to be as wide.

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

**Kept:** `par(mfrow)`, `layout()`, `par(cex)`, `las`, `mgp` and the rest set
before a plot (margins always were the plot's own, whatever `par(mar)` said); every argument in the table of `...` above;
drawing over a plot afterwards with base graphics, since the replay leaves the
data's coordinates current; `add = TRUE` of `envfit()` and `ord_surface()`.
Arguments that only R's devices know (`family`, `bty`, `tck`, `tcl`, `mgp`,
`fg`) go to the base function that draws the mark, as before.

**Lost**, now that R's own drawing code is gone (each is an error of class
`mieco_input_error` that names the argument):

- `type` other than the plot's own, `"n"` and, for points, `"p"`; `log` for an ordination, for an
  axis of names, and for one that reaches 0. Elsewhere `log` works, as it did (a rarefaction curve with
  `log = "x"`): of the plots of the validation tier with `log = "x"` and `"y"`, 212 have the same marks as before to 0.01
  points; a rank plot's bars differ by 0.6. An axis that began at 0 was drawn by R from `1e-307`, or without the values at 0, and is refused.
- The arguments of `boxplot()` that the core's boxes don't have (`CORE_BOX_ARGS`, `R/plot_core.r`: `notch`, `horizontal`, `outline`, ...),
  `panel.first` and `panel.last`, and an argument without a name.

Colours in `recordPlot()` are hexadecimal, not names.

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


## As built

2026-12-26. All of it is mieco's own R code, ported, but for the parts named
under "Provenance".

| File | Lines | What |
|:--|--:|:--|
| `figure.h` | 347 | everything below, declared, with what each function is in R |
| `figure.c` | 370 | the builders (`fig_mark()`, `fig_panel()`, `fig_figure()`), the device and the user's graphical arguments, windows, ticks |
| `figure_text.c` | 519 | widths, wrapping, category labels, labels that clear each other |
| `figure_widths.c` | 121 | the font's widths (`data-raw/figure_widths.py` writes it) |
| `figure_color.c` | 220 | palettes, gradients, colours by name |
| `figure_frame.c` | 345 | margins, axes, titles, legends (`plot_frame()`, `plot_annotate()`) |
| `figure_panels.c` | 311 | a panel per level (`plot_panels()`) |
| `figure_draw.c`, `figure_svg.c` | 399, 305 | where every mark lies on the page, for a pen (`fig_pen_t`), and the pen that writes SVG; one file until 2026-12-30 |
| `figure_pdf.c`, `figure_png.c`, `figure_letters.c`, `figure_font.c`, `figure_file.h` | 473, 553, 302, 465, 109 | the pens of PDF and PNG, and their font: ["Figures as files"](#figures-as-files-svg-pdf-png) |
| `overlays.c` | 315 | ellipses, intervals, hulls, spiders |
| `plot_ord.c` | 1,683 | the ordination scatter: groups, colours, texts, biplot scalings, arrows, centroids, strips, split results, `procrustes_test()`, `coinertia()` |
| `call_plot.c` | 118 | `.plot`, `.svg`, `.figure_file`, `.overlay`, `.scale` |
| `src/r_plot.c`, `R/plot_core.r` | 38, 235 | R's hooks and its replay |
| `python/mieco/_plot.py` | 503 | `mieco.Figure`, and its replay on matplotlib |

64 kB of `src/core/` compressed, 40 of them for every family. The entries' names
begin with a dot, so that no binding shows them as functions: `.plot` takes `x`,
`type`, `args` (the user's) and `device`; `.svg` takes a `figure`.

**R** draws the scatter of an ordination, of `procrustes_test()` and of
`coinertia()`, alone or split, from the list. `R/plot_overlays.r` calls the core
for its regions (`plot_ternary()` uses them too), 170 lines less. The drawing
code it had is gone (below, "The old code"). A figure takes from 1.2 ms (2.2
before) to 6.6 ms for six panels (41).

**Python:** `ord.plot(groups="site", data=meta)` is a `mieco.Figure`: shown by a
notebook as the core's SVG, `.save("x.svg")` without matplotlib, `.draw()` as a
matplotlib figure whose panels are Axes in the data's coordinates. Text is measured
by the core's tables where matplotlib has a font of these widths, else by
matplotlib, and the figure is laid out again.

**The command-line program** makes two calls: `mieco_call(".plot", ...)`, then
`mieco_call(".svg", ...)`, whose string is the file. It has every plot that `.plots` lists, as
`--plot` of the command that makes the result and as `plot_*` commands on a result file
(`plans/cli_native.md`).

### What differs from the figures before

Each figure was drawn twice into a PDF, by the old code and the
new, which compared the marks one by one: the text and its size, face and colour, each
path, its colours, width and dashes, and every coordinate. **In 1,453 figures no
coordinate is more than 0.01 points off** (the PDF's last digit): 30 ordinations with
seven kinds of ellipse, four scalings, 19 kinds of groups, 48 sets of arguments of
`...`, 12 sizes of device, 8 settings of `par()`, 18 split results in some 25 ways, and
mistakes (about 40, and six for each split result), whose messages are the same. What
does differ:

1. **A split figure after `par(ps = )`**: the old code measured with lines of
   another height than it then drew, so margins move, by up to 13 points at `ps = 9`.
2. **A split figure on a screen or a PNG** is measured on that device; the old
   code measured on a PDF of the same size and drew on the device. With level
   tick labels (`las = 1`), whose widths count, the plot regions begin up to 3 points
   further left (a PNG of 96 dots to the inch, `svg()`); with the default, nothing moves.
3. **A hull** is drawn from another vertex, and a point on the straight line
   between two corners is no vertex. The outline is the same.
4. **A group whose samples all have one value**, in a one-axis `ca()` or `cca()` (which
   have weights), drew an interval of rounding errors; it now has none, and
   the warning names it.
5. **Not seen, but there:** an error of a colour or of `xlim` is `mieco_input_error`
   and leaves no page; `recordPlot()` has `"#4D4D4D"` where it had `"grey30"`
   (four tests of ours read that); each warning is given once.

### Provenance

- **The font's widths:** Arimo 1.31, Apache-2.0 by its own name table; a stanza in
  `inst/COPYRIGHTS`, Google Inc. in `DESCRIPTION` already.
- **Ticks, windows, the places of an axis's and a legend's parts, the shapes of
  the 26 symbols, which tick labels are left out:** from R's help pages and from its
  output (`par("usr")`, `axTicks()`, `pretty()`, what `legend()` returns, uncompressed
  PDFs), by experiment. No source of R's was read for this.
- **`hcl.colors()`'s colours:** the CIE's and the sRGB standard's formulas, and those
  published by Zeileis et al. (2009, 2020), written down from what is generally known of
  them: neither the papers nor any source was open. The palettes' parameters are what
  `hcl_palettes()` of colorspace (BSD-3) prints. The same colours for every number of steps
  tried (2 to 256).
- **The convex hull:** Andrew's monotone chain (1979), written the same way, in place of
  `chull()`; the steps 1, 2 and 5 of the ticks, likewise, with the places where one gives way to
  the next as measured (above).

### What was learned

- **`par('csi')` is right only after `plot.new()`** when `par(cex = )` was set, so the device
  is read in two steps: its settings first, its size and heights once the figure is open.
- **`par('cin')` doesn't follow `par('cex')`.** The room that `plot_legend_layout()` keeps
  is in the first, and the legend is drawn in the second. Kept as it was.
- **An empty tick label pushes its neighbours away** in `axis()`; a missing one doesn't.
- **PDF rounds type to whole points,** so R's own widths jump with the size, and a layout
  measured on a PDF differs from the font's by some 4% for type of 9.6 points.
- **`paint-order`** (a halo in one element of SVG) is unknown to several programs; the halo is
  a second text.
- **Measuring three times is cheap in C:** a figure of six panels takes 6.6 ms, where it took 41.


## Families 2 to 4, as built

2026-12-26. The other scatters; the curves and the boxes follow. What they share came first.

### What was added for all of them

| File | What |
|:--|:--|
| `figure_chart.c` | **a chart** (`fig_chart_t`): a plot of one region described before the device is known. A maker fills in its limits, texts, legend and a list of what to draw: marks in the data's coordinates, or a function that is called when the window is there. Lines, steps, bands, segments, lines across, `type = "b"`, text beside points, axes with given ticks, points in the user's style; and a page divided into a grid of cells |
| `plot.h`, `plot_data.c` | what a plot reads of a result (columns, attributes, groups) and of the user's arguments, with R's errors; names, numbers and plurals in the plots' words |
| `plot_split.c` | a split result for any chart: `pl_figure()` makes the chart of each level, gathers what all panels have (`panel_keys()`, `panel_places()`), and gives them to `fig_panels()` |
| `figure_frame.c` | `fig_plain()`: `plot_do()` without a frame, whose margins are the device's; logarithmic axes; categories on the y axis; keys of lines and of boxes in a legend |
| `figure.c`, `figure_svg.c` | windows and ticks of logarithmic axes; text with parts below, above or slanted |

**A plot is one function**, `void make(const mi_node *x, pl_ctx_t *k, fig_chart_t *c)`, and one
row of a table that names the kinds of result and the types it draws (`PLOTS_DA`, ...).
`call_plot.c` looks them up; the entry `.plots` (new) gives the table to the bindings, and R asks it in
`core_draws()`, which `plot_route()` and `plot_split()` call for every plot. So R needs no line
of its own for a new one. `.plot`, `.svg`, `.overlay` and `.scale` keep their names and
arguments; `.plot`'s `device` may have `mai`, `usr` (for `add = TRUE`) and `col`; `.scale` has
`what = "log ticks"` and takes `log` for a window.

### What was measured of base graphics

With *lu* a line of the margin (`par("csi")` x `par("mex")`), from uncompressed PDFs:

- The baseline of an x title is (`mgp[1]` + 0.8) lu under the plot region, of a y title (`mgp[1]` + 0.2) lu to
  its left. A title alone is centred in the top margin; with `line = l` its baseline is l lu above.
  `mtext(outer = TRUE)`: (line + 0.2) lu above, (line + 0.8) lu below.
- `legend()`: a character is `cin[1]` x `cex` wide. A point's key is at 1 and its text at 2 of them; a line's from 1 to 3, text
  at 4; with both, the line from 0.3 to 2.3, the point at 1.3, text at 3.3; a box's from 1 to 1.8, a quarter of a line
  up and down, text at 2.8.
- `type = "b"` leaves half a lu free at each end, and draws nothing between points closer than one.
  `text(pos = )` is half a lu away. A straight line (`abline()`) goes from edge to edge of the region.
- **Logarithmic ticks**, for a window of lo to hi in powers of ten with d = floor(hi) - ceil(lo): below one decade the linear
  rule; d to 2, the 1, 2 and 5 of each decade; 3, the 1 and 5; from 4, every max(1, d / n)-th power. (Of 20,000 random windows 397 differ,
  where `par("lab")` asks for nine ticks or more.)
- Labels across an axis are left out when they are closer than 1.25 of a capital's height; the device's height,
  which on a PDF is that of type of whole points.

### The other scatters

Drawn by the core: volcano, effect, MA, rank, dispersion and voom plots of every differential abundance
test (`plot_da.c`), and the rank plot of an ordination's loadings; `abundance_classes()`, `core_occupancy()`,
`core_features()`, `neutral_model()`, `niche_breadth()` and its test, `distance_decay()`,
`beta_partition()`, `assoc_cohesion()`, an `assoc_network()`'s roles, `assembly_processes()`,
`decontam()`, `random_forest()`'s predictions, the two plots of a batch correction (`plot_scatter.c`); `envfit()`
and `ord_surface()`, also with `add = TRUE`, `dbmem()`'s maps, `diablo()`'s three, `plot_frequency()` (`plot_fitted.c`);
alpha diversity against a number (`plot_alpha.c`). Alone and split.

**Compared:** 289 figures in the build tier (145 plots, twice), 2,500 random ones in the validation tier (arguments of `...`, sizes,
`par()`): the same marks to 0.01 points, but for these.

| | What differs | Points | Which |
|--:|:--|--:|:--|
| 1 | Category labels at 45 degrees, or on their side, or of a smaller size, although the margin was made for them as they are: whether they fitted in it was a matter of rounding. `abundance_classes()`, `core_features()` with `cex.axis` | to 23 | a fault of the old code |
| 2 | A rank plot in a figure too small for its margins (3.5 inches): they were shrunk twice | to 7 | a fault |
| 3 | The subtitle of a rank plot was "grpb: ..." where the volcano plot has "grp = b: ..." (both now, in the old code too) | | a fault |
| 4 | `par(cex = )` set, and a legend, subtitle or caption: the margins were of `cex` 1, else of the other | to 15 | a fault: now always of the `cex` |
| 5 | A split `distance_decay()` with `las = 1` and free y axes: no room for the tick labels | 23 | a fault |
| 6 | `neutral_model()` of two groups: the second panel had the room of the first's title too. And `par(oma = )` is not kept by plots that divide the page | 14 | a fault; as split plots do |
| 7 | `ord_surface()`: the labels of the contours are elsewhere on their lines, on the straightest stretch; and at a saddle of a grid's cell the two pieces may be joined the other way (84 of 300 grids of random numbers; none that was fitted) | | R's rules for these are not documented |
| 8 | `plot_frequency(models = FALSE)`: the legend's text is closer to its points | 6 | a fault: room for lines without any |
| 9 | `diablo()`'s: a long title is wrapped (it ran off the page), `caption` is drawn (it was a warning), and `pch`, `cex`, `xlab`, `ylab` are taken (they were errors) | | a fault |
| 10 | A tick label across an axis that just clears its neighbour, or just doesn't (see above) | | the core's measure is the font's, not a PDF's |

### The curves

Drawn by the core (`plot_curve.c`; of the ordinations in `plot_ord.c`, of `alpha_gam()` in `plot_alpha.c`):
`rarefaction_curve()`, `hill_extrapolation()`, `species_accumulation()` and its pool, the power of a design,
`random_forest()`'s ROC, precision-recall and tuning curves (of a split result, one figure with a curve per level),
`coda_lasso()`'s and `elastic_net()`'s path, cross-validation and precision-recall, `principal_response_curves()`,
`mantel_correlogram()`, `phylo_signal()`, `volatility()`, `feature_volatility()` (bars and a chart, the page
divided 1 to 2), `core_features()` and `core_occupancy()`, `assoc_rmt()`, `assoc_network_robustness()` (up to three side by
side), `spiec_easi_*()`'s path, `bioenv()`, `forward_select()`, community types by number, the
tuning of `splsda()` and `diablo()`, `da_sensitivity()`, `titan()`, `alpha_gam()`'s smooths, `ctf()`'s trajectories, `rpca_joint()`'s
cross-validation error.

**Compared:** 1,500 random figures while it was written, then with the scatters in the same two test files. The same marks to
0.01 points, but for these.

| | What differs | Points | Which |
|--:|:--|--:|:--|
| 1 | `rarefaction_curve(x_scale = "sqrt")` with `groups`: the groups' median curves had only the depths whose square root has 15 digits or fewer; now all | | a fault of the old code |
| 2 | `feature_volatility()` on a page under about 7 inches wide: the right panel's margins were shrunk as if it were as narrow as the left one | to 8 | a fault |
| 3 | `principal_response_curves()`: the weights' names are spread by the height of the type, which on a PDF is of whole points | to 1.5 | the core's measure is the font's |
| 4 | `phylo_signal()`: a title too long for the figure is wrapped (it ran off the page) | | a fault |
| 5 | A panel that says why its level wasn't tested has tick labels of the user's `cex.axis` as the others do, and the user's `bty` | to 8 | a fault |

### The boxes

Drawn by the core (`plot_box.c`; the tests of alpha diversity in `plot_alpha.c`): `plot_box()` of `alpha_wilcoxon()`,
`alpha_ttest()`, `alpha_kruskal()`, `alpha_lm()`, `alpha_gam()` and `alpha_clme()` (with its line of constrained means), with points,
brackets or letters; `dysbiosis_score()`, `stochasticity_ratio()`'s bootstrap values, `first_differences()` and
`first_distances()`, `log_ratio()` and `balance()` (by group, or against a number), `species_accumulation()` in random orders,
`valencia()`'s scores. A box's numbers are the core's: Tukey's hinges, whiskers to the furthest value within 1.5 times
their distance (`?boxplot.stats`). The letters are `pairwise_letters()`'s own code. The room for brackets is worked out once the
margins are there (`fig_chart_t.room`), and panels that share a y axis have the most that one of them needs.

**Measured of `boxplot()`:** a box is `boxwex` wide, and half that when it is the only one; its whiskers' ends are half as wide as it. It is
drawn in this order: its fill, the median (three times the width, with ends that don't stick out: `cap` "butt"), the
whiskers (dashed), their ends, its outline, the values outside.

**Compared:** in the same two test files (now some 640 figures, and 4,000 random ones). The same marks to 0.01 points, but for these.

| | What differs | Points | Which |
|--:|:--|--:|:--|
| 1 | Panels that share a y axis, and plots with `ylim`: the left margin was made for the tick labels of the panel's own values, not for those drawn; it is now made for those | to 17 | a fault of the old code |
| 2 | Letters in panels: the room above the boxes was that of type of full size, in panels whose type is smaller | to 5 | a fault |
| 3 | The names of groups under boxes: number 1 of the scatters | to 9 | a fault |
| 4 | `species_accumulation()`'s outliers where type is smaller (`par(mfrow = c(2, 2))`, small panels): their size was reduced twice | 0.5 | a fault, of `boxplot()`'s defaults |
| 5 | `bty` works in a box plot (it was left out); `first_differences()` and `first_distances()` take `main` and `ylab` (they were errors) | | a fault |

### The old code, and what is kept of it

R's drawing code of the four families is gone, and `options(mieco.old_plots = TRUE)` with it: 5,900 lines of `R/` (71 kB compressed)
fewer. What stays in R draws what the core doesn't yet (bars, histograms, forests, dot charts, heat maps, networks, trees, ...), or is
theirs too (`plot_layout.r`, `plot_panels.r`, and `plot_overlays.r` for `plot_ternary()`). A function `plot_mieco_<kind>()` all of whose plots are the core's
is its arguments alone, `drawn_by_core()`: R matches and checks a call by them.
Comments in `src/core` name the R functions that were ported; those that are gone are in commit `3b99393b`, the last with both.

**The evidence, taken before it went** (2026-12-26, R 4.3 on Linux, `pdf()`'s Helvetica):

- The last comparison of random figures of families 2 to 4, by the code as it is now: 4,000, of which 3,999 have the same marks to 0.01 points
  (the worst 0.0100), and one a tick label fewer (number 10 of the scatters).
- The first family: 1,453 figures (above), and once more with these.
- **931 calls with the marks of each**, `tests/full/expected/plot_marks.rds` (1.5 MB, not in the tarball; `tests/full/plot_marks.r` says how they
  are packed): each plot of 145 results, half of them with arguments too, 260 with random arguments, sizes and `par()`, and 127 of ordinations.
  913 are the marks that both codes drew. The other 18 are the core's, since they differ as the tables above say (contours 2, the names beside
  response curves 4, boxes of panels that share an axis 5, and seven random ones on small pages or in small type).
- **290 mistakes** with what was said of each: the same words as before, but for `xlim` (now an error of mieco's) and
  `rpca_joint()`'s curve with a wrong `legend` (now refused).

The build tier draws half of them, the validation tier all, and 3,000 random figures that must be drawn, or refused by an error of mieco's, with
finite marks and an SVG of the same texts. `data-raw/plot_marks.r` lists what a change of the code
changes, and keeps new marks for what is meant to.

### Bytes, and what is left

Compressed (`tar | gzip -9` of `src/core`): the scatters and what is shared 72 kB, the curves 31 kB, the boxes 12 kB.

**Open decisions**

1. **Faults of the old code that the new one doesn't repeat** (the tables above). *Keep the new figures.*
2. **`plot_frequency()` and `plot_ternary()` have no result object**; the first is drawn as a kind of its own,
   "frequency", that only the drawing knows. *Leave it so* until such functions are native.

### What the recipe got wrong

- "An `xcat`, a frame": most of these plots have no frame (`plot_do(frame = FALSE)`): their margins are the device's. That took
  `fig_plain()`, and the positions above.
- A plan and a drawing function for each plot is more than they need. A chart has the
  plan; only what depends on the window (labels, contours, text beside points) is a function.
- "`core_draws()` gets the kind; the drawing function calls `core_plot()` first" would have been 60 edits. One in `plot_route()` does.
- The estimate of 900 lines was 3,100, half of them the texts of 30 plots.
- Comparing default figures finds a third of the differences. The random arguments found the rest, and more
  faults of the old code than of the new.


## Families 5 to 10, as built

2026-12-26. Compared as the earlier ones were: the old code of the commit before (`1ec5091d`) and the new
each drew the same calls into PDFs, whose marks were matched one by one (each with the nearest of its kind
and style, as bars and axes are drawn in another order). "Points" is how far a mark moved.

### What was added for all of them

| File | What |
|:--|:--|
| `figure_image.c` | **the mark `image`**, a grid of coloured cells; which cell has which colour; keys of colours; dendrograms; names under a plot |
| `figure_chart.c` | names beside the plot at the left; labels without an axis's line (`bare` of the mark `axis`); a chart with margins of its own (`margins`), or with something of its own under a panel's axis (`foot`) |
| `figure_frame.c` | a legend of boxes (`box`), of labels in several faces (`font`), of lines of several widths |
| `plot_split.c` | a test's p-values adjusted over the levels, in each level's result |

### Bars and histograms

Drawn by the core: `plot_null()` of every permutation test and of `assoc_network_random()`, `plot_bar()` of
`mrpp()`, `permdisp()`, `mirkat()`, `assembly_processes()`, `icamp()`, `stochasticity_ratio()`, `sourcetracker()` and `feast()`, community
types, `dbmem()`, `lefse()`, `indicator_species()`, `random_forest()`, `varpart_hierarchical()` and `diablo()`; `beta_partition_multi()`'s;
the histograms of `decontam()` and `assoc_rmt()` (`plot_bar.c`); and `plot_composition()`, with its heat map (`plot_table.c`).

**Measured of `barplot()` and `hist()`:** bars are 1 wide and 0.2 apart, the first from 0.2; their axis has 4% more at each end, that of
their values none; where no limits are given, the values' axis goes from 0 to the longest bar, with a hundredth of that on 0's other
side. A legend's boxes are 0.8 of a character wide and half a line high. A histogram that counts has no ticks between whole
numbers (R 4.2 on; before that it had). The step of `pretty()` for one value is that of three quarters of it.

**Compared:** 107 figures with their defaults, and 5,900 random ones (arguments, sizes, `par()`), and 380 of
`plot_composition()`: the same marks to 0.01 points, but for these.

| | What differs | Points | Which |
|--:|:--|--:|:--|
| 1 | Names of groups or samples under bars that would touch were left out by `axis()`: `permdisp()`, `mrpp()`, `mirkat()`, sources. All are there now, slanted, upright or smaller | | a fault of the old code |
| 2 | `plot_null()` of a split result: its y axis had no title ("Frequency"), and the left margin was made for the values of the statistic, not the counts | to 40 | a fault |
| 3 | `beta_partition_multi()`'s densities: `density()` approximates the sum of kernels, the core sums them | to 0.6 | the core's is exact |
| 4 | `indicator_species()` that found nothing: an axis from 0 to 1, not to 1e-9 | | a fault |
| 5 | `col` in `plot_bar()` of a random forest and of `icamp()`, and in the legends of these and of `assembly_processes()`: ignored | | a fault |
| 6 | With `par(fg = )`: the dashed line's key is drawn in the line's colour | | a fault |
| 7 | Names of categories in panels take the user's `col.axis`; `cex.names` works in every bar plot; `cex` doesn't change the numbers of an axis | | faults |
| 8 | `freq = FALSE` for `decontam(method = "either")`: the axis fits the densities (it was made for the counts) | | a fault |
| 9 | Panels of names slanted or not, sample names that just fit: numbers 1 and 10 of the scatters | to 16 | the core's measure is the font's |
| 10 | `cex` and `horiz` no longer stop with "argument 3 matches multiple formal arguments"; a page too small for `plot_composition(heatmap = TRUE)`'s margins has smaller ones | | faults |

**No longer taken** (input errors that name the argument): of `barplot()`, `width`, `space`, `beside`, `density`, `angle`, `legend.text` and the like; of `hist()`,
`density`, `angle`, `labels`, `right`, `nclass` and the like (`CORE_BAR_ARGS`, `R/plot_core.r`), and a function as `breaks`.

`plot_composition()` and `plot_abundance()` return no result object: R works out what to draw, and gives it to the core as an
object that only the drawing knows ("composition", "abundance"; `src/core/plot_table.c` says what is in it), as `plot_frequency()` does.


### Dot charts, forests and signatures

Drawn by the core: `plot_dotchart()` of `ancom()`, `fastancom()`, `ancombc_global()`, `ancombc_trend()`, `simper()`, `assoc_pairs()`,
`mantel_regression()`, `network_vulnerability()`, `mpd_ses()` and `mntd_ses()`, and of the tests of a split result, a row per level;
`plot_signature()`; `plot_forest()` of `titan()` (all in `plot_dot.c`), of the 16 differential abundance methods (`plot_da.c`), and of tests of
alpha diversity, split ones too (`plot_alpha.c`). With these, every plot of a differential abundance method and of alpha diversity is the core's.

| File | What was added |
|:--|:--|
| `figure_chart.c` | margins that a plot makes wider for its names (`sides`), and where its titles begin then (`text_left`); room at the right in a frame (`right_room`); a chart drawn on a page that is open (`fig_chart_page()`), for a layout that was measured first |
| `plot_split.c` | `pl_split_rows_read()`: the levels of a figure with a row for each |

**Measured of `dotchart()`:** the rows are at 1, 2, ..., in a window from 0 to one more than the last, without the usual 4%. With groups, the last group is
at the bottom: its rows, its name on the row above them, an empty row. The names start at the same place, the widest 0.1 inches from
the plot; the groups' names 0.0875 further left, or as far as the widest needs. The left margin is the right one, a sixteenth of an inch, and the widest
name (an eighth more where there are groups).

**Compared:** 83 figures with their defaults and 5,000 random ones: the same marks to 0.01 points, but for these.

| | What differs | Points | Which |
|--:|:--|--:|:--|
| 1 | `plot_signature()`'s title was one line, over the plot beside it; it is wrapped in its own half. The right half's title and subtitle were wrapped to the left half's width | to 20 | faults |
| 2 | `main` did nothing in `plot_signature()` | | a fault |
| 3 | `cex` in a dot chart: the points and the names. `dotchart()` changed the margins and the numbers of the axis too, and the subtitle was over the title | to 60 | a fault |
| 4 | `las`, `cex.axis`, `axes`, `xaxt` in a dot chart: ignored by `dotchart()` | | faults |
| 5 | `cex.axis`, `cex.main` or `cex.sub` with `simper()` was taken for `cex`: fewer pairs were shown than there is room for | | a fault |
| 6 | More colours in `col` than rows: the first names were written twice, one over the other | | a fault |
| 7 | `col` with `mpd_ses()` and `mntd_ses()` stopped with an error | | a fault |
| 8 | `ylim` in a forest: the names of features outside it are not written beside the plot | | a fault |
| 9 | `las = 0`: the names of a dot chart's rows were written upright, one over the other; they are level | | a fault |
| 10 | A page too small for the names has a plot 0.3 inches wide, and smaller margins | to 95 | the core's rule for all plots |


### Heat maps

Drawn by the core (`plot_heat.c`): `plot_heatmap()` of distances and associations between features (the order by clustering or group, the scale and
key), `ancombc_pairwise()`, `ancombc_dunnett()`, `random_forest()` (the confusion matrix), `cross_assoc()`, `halla()`, `indicator_species()`, `icamp()`,
`variation_array()`, `zero_pattern()`, `nodf()` and `da_sensitivity()`; `plot_detection()` and `plot_groups()` of `core_features()`. (`plot_abundance()` came
with the bars.) Dendrograms and tracks of annotations are `plot_abundance()`'s.

| File | What was added |
|:--|:--|
| `figure_frame.c` | a caption below the names under a plot (`foot`, `foot_from`), and titles that keep clear of what is above it (`head`): a plot's `sides` say where |

**Measured of `image()`:** with `zlim` and k colours, the range is cut into k equal steps, and a value on an edge (to a millionth) is in the lower one. A
window is exactly the cells.

**Compared:** 114 figures with their defaults and 4,100 random ones: the same marks to 0.01 points, but for these.

| | What differs | Points | Which |
|--:|:--|--:|:--|
| 1 | The box around a heat map was drawn twice, one over the other | | the same picture |
| 2 | Names of features in `core_features()`'s plots: they were 0.7 of a line high whatever the room, and touched where there are 20 or more; they shrink | to 21 | a fault |
| 3 | The black edge of the numbers of `halla()`'s blocks | 0.1 | none to see |
| 4 | `axes = FALSE` leaves the box out too, as it does in a scatter; `axes = TRUE` wrote numbers over the names | | a fault |
| 5 | `col.axis` colours the names; `ann = FALSE` leaves out the axis title of `core_features()` and all titles of `zero_pattern()`; `xlab` replaces the first | | faults |
| 6 | `xlim`, `ylim`: names of rows and columns outside them are not drawn | | a fault |
| 7 | One feature, or one block: the outline reached into the margins, as `image()` makes a single row smaller than a cell | | a fault |
| 8 | `zero_pattern()`'s titles and caption were wrapped after a number of letters; now by their width. In a page divided by `par(mfrow = )` its type isn't scaled twice | to 13 | faults |
| 9 | `da_sensitivity()` on a small page stopped with "figure margins too large" or had next to no plot; its margins shrink | to 35 | a fault |

A distance matrix of more than 100 samples is a picture in a PDF (`rasterImage()`), as it was.


### Trees

`plot_tree()` in its seven layouts, with its values, and LEfSe's cladogram (`plot_phylo.c`; `plot_tree.c` has the walk). `plot_tree(res)` of a `lefse()` result
is drawn from the result; of a tree, a taxonomy table, an `rpca_phylo()` or a `philr()` result, R works out the tree and its values and hands them over as an
object that only the drawing knows ("tree").

| Where | What was added |
|:--|:--|
| the node | in a text, `angle` and `h` may be one for each label (all three replays); a figure may have an element `value`: what a function that draws returns, here the nodes' places |
| `R/plot_core.r` | the replay passes on that value; a window that ends at its limits with one scale for both axes |

**Compared:** 1,350 random figures: the same marks to 0.01 points, but where a page is so small that names take more than three quarters of
it. There the gap between a tip and its name is now 0.06 inches in both directions (it was up to 1.8 points off).


### Diagrams: networks, circles and sets

`plot_network()` of one network, of two side by side and of the pairs that differ (`plot_net.c`); `diablo()`'s `plot_circos()` (with its other plots in
`plot_fitted.c`); `plot_venn()`, fixed and in proportion, and `plot_upset()` (`plot_sets.c`). With them every plot of a result is the core's.

| Where | What was added |
|:--|:--|
| the node | in a text, `v` may be one for each label as `h` and `angle` are; a line may have a `cap` (all three replays) |
| `figure_chart.c` | a chart may work out its limits once the plot region is known (`window`): the diagram in proportion has its labels fitted to it |
| `plot.h` | the legend of a page of several plots (`pl_page_legend()`, of lines too); a curve through three points (`pl_curve_between()`: an X-spline, from its authors' paper of 1995); texts and names in a page's own parts (`pl_margin_text()`, `pl_row_names()`) |

**Compared:** 28 plots as they are and 2,000 random figures: the same marks to 0.02 points but for the following; the curves of a circle to 0.02 points
(`xspline()` divides them into another number of pieces); the table that `plot_venn(layout = "proportional")` returns, to 1e-7.

| | Difference | Points | |
|--:|:--|--:|:--|
| 1 | `caption` in `plot_venn()` of `varpart()` and `varpart_hierarchical()` stopped with an error about `digits` | | a fault of the old code |
| 2 | `plot_circos()`: `sub`, `caption`, `xlab`, `cex.main`, `ann`, `xlim` did nothing, and a long title ran off the page | | faults |
| 3 | `axes = TRUE` in a network or a diagram drew axes of coordinates that mean nothing; it does nothing now, as in heat maps | | a fault |
| 4 | `ann = FALSE` left the title of `plot_upset()` and of two networks there | | a fault |
| 5 | `plot_upset()`: `cex.main` and `font.main` work, a long title is wrapped; `xlab` and `ylab` (written over the bars) do nothing, `yaxt = "n"` works; with `par(las = 1)` the axis titles were turned over the plot; the caption takes a line less in a page under 5 inches, and the matrix that much more | to 5 | faults |
| 6 | `plot_upset()` with a `ylim` below the largest tick: the axis's line ends at the last tick that is seen | | as in every plot of the core's |
| 7 | Names of nodes under `par(mfrow = c(2, 2))` | 0.6 | their distance was measured before the type was made smaller |


### Triangles and balances

`plot_ternary()` and `coda_dendrogram()` (`plot_coda.c`). Both work out their own data from a table and return it; they hand the drawing an object that only
it knows ("ternary", "balances"), as `plot_tree()` does. (Since 2026-12-31 the core works them out:
["Functions that draw what they compute"](#functions-that-draw-what-they-compute).)

**Compared:** 900 random figures.

| | Difference | Points | |
|--:|:--|--:|:--|
| 1 | The names at a triangle's corners, and the labels of its lines; a label that just clears a corner's name, or just doesn't | 0.25 | the core's measure is the font's, not a PDF's (whole points) |
| 2 | A dendrogram's features and boxes were fitted to the page before the margins were made for the caption, the subtitle and the legend: where these take more than the device's margins, names were too large, or in the wrong place | to 60 | a fault |
| 3 | A dendrogram with `legend = "bottom"`: the legend's room is added to the caption's | 6 | a fault |

With these, no plot of mieco's is drawn by R code any more: `plot_do()`, `plot_frame()`, `plot_panels()` and what they called (`R/plot_layout.r` and most of
`R/plot.r` and `R/plot_panels.r`) are gone. In R are left the replay (`R/plot_core.r`), what `add = TRUE` draws over panels that are there (`R/plot_panels.r`),
and the functions that make the data of a plot that has no result.


### Bytes, and what is left of the old code

| Commit | `src/core/` compressed, kB | `R/`, lines |
|:--|--:|--:|
| Bars and histograms | +36 | -1,605 |
| Dot charts, forests, signatures | +20 | -1,404 |
| Heat maps | +23 | -1,419 |
| Trees | +14 | -957 |
| Networks, circles, sets | +24 | -1,292 |
| Triangles, balances, and the frame, panels and legends of R | +6 | -1,926 |


## Functions that draw what they compute

2026-12-31. `plot_abundance()`, `plot_composition()`, `plot_ternary()`, `plot_frequency()` and `coda_dendrogram()` take a table, not a
result, and return what they drew. They were the last R code of a plot; now each is a call of the core's (`native_fn()`), and Python and the
C program have them. Ported from mieco's own R code (MIT, the owner's; `plot_frequency()`'s fitted lines are decontam's, Artistic 2.0, as before:
`inst/COPYRIGHTS`); no other source was read.

| File in `src/core/` | |
|:--|:--|
| `call_ternary.c`, `call_dendrogram.c`, `call_composition.c`, `call_abundance.c`; `call_decontam.c` for `plot_frequency()` | each function: its table, and the object that is drawn |
| `call_drawn.c` | what they share: samples and groups, colours, the legend's room, panels of a `split`, orders and trees |

**A result says how it is drawn.** The function returns R's value with an attribute more, `.figure`: a list of `x`, what is drawn (the
table, or an object that only the drawing knows), `type`, its plot, and `args`, the plot's arguments, those in `...` among them. A binding takes the
attribute off and gives the three to `.plot`, with its device. So the core's functions know of no device, and a colour that is the device's own
(`par("fg")`) is missing in `x`: the drawing puts it in. Rejected: a `.<name>` of the core's beside each function, which would check every argument twice.

| | The table | The figure |
|:--|:--|:--|
| R | returned, invisibly | drawn on the open device (`native_draw()`) |
| Python | `figure.table`, a `Result` | returned, a `mieco.Figure`; `width` and `height` are arguments |
| Command line | `--out`, `--result` | `--plot`, which must be given. `--main`, `--xlab`, ... are flags of the command's own |

`cli_table()` has the table: of `plot_composition()` its `table`, a row per sample and segment; of `plot_abundance()` its `values`, a row per feature.
In the schema a function that draws has `returns$figure`, `coda_dendrogram()` too. Galaxy and nf-core have had a tool and a module of each since 2026-12-31 (below, decision 3).

**How it was tested.** The old code and the new were run on the same calls, and value, attributes, visibility, warnings, messages, errors
and the figure's node compared by `identical()`:

| | Chosen calls | the same | last digits | differ | | Random calls | the same | last digits (at most) | differ |
|:--|--:|--:|--:|--:|--|--:|--:|:--|--:|
| `plot_frequency()` | 354 | 354 | 0 | 0 | | 2,000 | 1,948 | 52 (1.1e-15) | 0 |
| `plot_ternary()` | 2,572 | 2,359 | 4 | 209 | | 2,000 | 1,988 | 12 (2.2e-16) | 0 |
| `coda_dendrogram()` | 1,205 | 1,130 | 8 | 67 | | 2,000 | 1,903 | 97 (3.2e-16) | 0 |
| `plot_composition()` | 1,712 | 1,712 | 0 | 0 | | 2,000 | 2,000 | 0 | 0 |
| `plot_abundance()` | 3,664 | 3,662 | 0 | 2 | | 2,000 | 1,976 | 20 (1.5e-16) | 4 |

With studies as `counts` (a moxi object, a stand-in of rbiom's, a data frame, a sparse matrix; ranks and columns by name; a study's keys on and off), 2,800
calls more: the same values, conditions and PDFs to the byte, but for one last digit.

The last digits are of sums: the core's are compensated, R's `sum()` is of `long double`. `native_drawn.rds` keeps the 9,229 chosen calls that
don't differ, `test_core.c` has 12 digests of the old code's numbers, and each figure is drawn there too.

**What was run** (2026-12-31): the build tier with the C program (74,585 results; R 4.3.3), and its files that concern these functions on R 4.0.5 and 4.6.2
(18,206 each); the files of the validation tier that use them or what moved, `test-cli_c.r` among them, whose random calls draw the five; CTest (`core`, `core_exits`, `cli`);
`test_core` with the address and undefined-behaviour sanitizers, and for Windows (MinGW, under Wine); Python's tests. For Arm (QEMU, a static build) `test_core` passes but for its
walk without memory through `.convert()` and `.write_result()`, which fails there at 92c9aad6 as well. *Not run:* macOS; the rest of the validation tier.

**What differs, on purpose:**

- A colour that is none ("`col` must be colours: "x" is none."), or a `col` that is no vector, is an input error; the device refused it, once the
  page was begun. `0`, `TRUE`, `Inf` and an empty vector as `col` are what other plots make of them.
- `pch` of letters is in the legend too, without base R's "NAs introduced by coercion"; an empty one, or a list, is the default.
- `plot_ternary()` with groups both missing and called "NA": both have their ellipses. A named logical vector as `parts` was an error.
  Two samples of one name: the same error, without base R's warning before it.
- `coda_dendrogram(type = )`: mieco's words, not `match.arg()`'s. A `basis` that is a data frame without row names has balances `b1`, `b2`, ..., as the
  help says, not `ilr1`, ....
- `plot_abundance()`: `col = c(0, 50)` are two colours of `palette()`. An expression as `main` is drawn. The key of a bar of numbers
  (`annotations`) keeps a tick at the end of its range where rounding had dropped it.


## Stored marks, on every platform

The PDFs whose marks are stored were made by R 4.3 on Linux. Other versions of R place a text up to 0.2 points elsewhere
(their metrics of Helvetica are rounded otherwise, and the layout is measured with them), and write letters that aren't ASCII
differently, so a comparison of PDFs holds on one machine only. What is the core's own is **the figure**, laid out with its own
tables of widths, and that is the same everywhere: `case_figures()` (`tests/full/plot_marks.r`) lays each stored call out for a
device of the case's size, and compares a digest of every panel and mark (what it is, its text and colours, how many
numbers it has and their weighted sum, to 1e-7) with the stored one. All cases are the same on R 3.6.3, 4.3.3 and 4.6.2, in the
C locale and in UTF-8. Where `MIECO_SAME_BITS=1`, the PDFs are compared too, with the marks that R's code drew.


## Figures as files: SVG, PDF, PNG

2026-12-30, by the owner's decision of that day. The PDF and PNG writers were the command-line program's for a day; how they work, and how
exactly they draw what the SVG does, is in [cli_native.md](cli_native.md), "Figures as PDF and PNG". Now they are in `src/core/`, and nothing
of a binding's is needed for a file: no graphics device, no cairo, no matplotlib, no zlib, no font of the machine.

**The entry:** `.figure_file` of `mi_call()` takes `figure`, `format` ("svg", "pdf", "png") and `dpi` (of a PNG; 150), and gives `bytes`, the file, as
whole numbers (no type of the API holds bytes, and a string ends at a NUL), and `lacks`, the letters that the font lacks, where there are any:
the binding says so in its own words. In C it is `fig_file()`. `.svg` stays, as text.

| Who | How a figure is saved | Written by |
|:--|:--|:--|
| The C program | `--plot x.svg`, `.pdf`, `.png`; `--plot.format`, `--plot.dpi` | the core, all three |
| The command line on R | the same | the core, all three: `core_page()` lays out what a call draws for a page, on no device (`R/plot_core.r`); `cli_figure()` writes it |
| Python | `Figure.save(path, format=, dpi=)`; `Figure.svg()`, `.pdf()`, `.png(dpi)` | the core, all three; matplotlib for its other formats (EPS, TIFF, ...) and with its own options |
| R | `pdf()`, `png()`, ... around `plot()` | R's devices, as ever. `core_file(core_page(7, 7, function () plot(x)), "pdf")` has the bytes, but is internal (open decision 2) |

**The two programs' files are the same bytes**, for every plot of every kind of result (`cli_plots_differ()`, `tests/full/cli_c.r`), and Python's
are too. For that, R's program has the names of colours that CSS has (decision 6: the command line's), not R's; and text is measured by the
core's tables, not on a device. *Lost there:* a PDF of the program on R had any letter that the machine's fonts have, by cairo; now East Asian
letters are boxes in a PDF or PNG, with a warning, as in the C program. An SVG has them.

**The font** has to be C source: R's `make` has no way to make bytes of a file, and three builds should not have three ways. `data-raw/figure_widths.py` writes
`figure_font.c` from the release's files: the seven tables that are used, of both faces, those of a kind side by side, gzipped (zopfli) and in
base 64, which the core unpacks (`mi_gunzip()`) for each file it writes. The glyphs in a PDF are the bytes that they were. Bytes in a tarball:

| How it could be carried | Compressed |
|:--|--:|
| The two files as an array of numbers | 54,900 |
| ... as base 64 | 52,200 |
| gzipped, as numbers | 54,700 |
| **gzipped, as base 64; tables of a kind together, places in `glyf` as lengths** | **42,000** |
| ... and the glyphs' flags, x and y apart, as WOFF2 has them | 38,000, for some 40 lines more: not done |

**Tests:** `test_core.c` (every letter of the font and its width, zlib's streams, the parts of both formats, and what is refused), `test-core_plots.r`,
`test-cli.r` and `test-cli_c.r` of both tiers, `python/tests/test_plots.py`, and CTest's `run_cases.py` with `figures.py`, as before.


## The recipe: the other families

**Corrected after families 2 to 4** (above, "What the recipe got wrong"). A family is one file, `src/core/plot_<family>.c`:
a maker for each plot, `void make(x, k, chart)`, and a table of them at its end, which
`call_plot.c` lists. Nothing in R changes. Do them in the table's order: each adds what a later one needs.

1. **Read** the R function and list its marks, its high-level call, and what it
   measures. Everything it says (titles, notes) is ported with it.
2. **Describe, then draw.** The maker works out all that doesn't depend on the device and fills in the chart
   (`fig_chart_t`), so that errors and warnings come first and once. What depends on the window is an item with a function
   (`fig_paint()`), which is called four times for each panel (thrice to measure):

   | The R code has | Write |
   |:--|:--|
   | `list(...)`, `plot_arg()` | `fig_args_read()`; what is the plot's own, its own reader |
   | `plot_do(fun, ...)`, its limits and texts | the chart's fields; `framed` for `frame = TRUE` |
   | `xcat = list(at, labels)` | `c->xcat` |
   | `points()`, `segments()`, `polygon()`, `text()`, ... | `fig_points()` with the user's style, `fig_dots()`, `fig_line_of()`, `fig_band()`, `fig_beside()`, or `fig_add(c, 0, "points", role, 1, "x", ..., NULL)` |
   | `abline()`, `type = "b"`, `axis(1, at = )`, `plot_axis()` | `fig_hline()`, `fig_joined()`, `fig_axis_at()`, `fig_axis_names()` |
   | `x$column`, `attr(x, "...")` | `pl_numbers()`, `pl_strings()`, `pl_need()`: an error when it isn't there |
   | `panel_is_one()`, `panel_keys()`, `panel_places()`, `panel_note()`, `panel_above()` | `k->one`, `pl_keys()`, `pl_places()`, `c->note`, `c->room` |
   | `plot_label()`, `plot_spread_labels()` | `fig_label()`; `fig_place()` and `fig_draw_placed()` |
   | `plot_legend_spec()` | `pl_legend()`, and the keys' shapes and dashes in `c->legend` |
   | `plot_fx(v)`, `grconvertX(v, 'user', 'inches')` | `FIG_INCHES`, or `fig_ux()`; `fig_x()` |
   | `plot_text_w()`, `plot_line_h()`, `plot_fit_text()` | `fig_width()`, `fig_line()`, `fig_wrap()` |
   | `plot_palette()`, `gradient_colors()` | `fig_palette()`, `fig_gradient()` |
   | `panel_shows_p()` | `c->shows_p` |
   | a `split` result | nothing; levels that are groups of one plot, or one curve each: a function of its own (`pl_plain()`) |

3. **A figure whose parts divide the page** (`layout()`): several `fig_new()` with
   cells of their own, `fig_panel()` for each, `fig_figure()` for all. No `layout()` in R.
4. **R:** nothing. The replay changes only for a new type of mark. Tests that read R's display list by colour
   (`'grey30'`), by line type or by a function's arguments need a change.
5. **Tests:** `test-core_charts.r` of both tiers takes a new plot by itself, from `schema_probes.r`; add results with more groups and
   levels to `PLOT_MORE` (`tests/full/plot_results.r`). Expect 0.01 points; look at each difference in the PDF's text
   (`stream_marks()`), not at pictures. **Take a column, an attribute or an element out of every result** and plot it: 12,000 such
   calls found 42 ways to crash R, all closed (`pl_need()`). Then one row in `test_charts()` of `test_core.c`, and one figure in
   `python/tests/test_plots.py`'s `others()`.
6. **Take the old code out in the same series of commits,** once the comparison passes and its differences are listed here. First add
   the family's figures to `tests/full/expected/plot_marks.rds`, with the marks that the old code drew. Then delete the functions
   that nothing reaches any more (from the exports, the methods and top-level code), and
   turn tests of deleted internals into tests of the figure (`tests/full/figure_parts.r`).

| Order | Family | Needs, beyond what is there | C, about |
|--:|:--|:--|--:|
| done | Other scatters: volcano, MA, occurrence, alpha against a number, distance decay, dispersion, `envfit` | logarithmic axes (window, ticks 1-2-5, `x_log`, `y_log` in the panel, both replays); legend keys of lines and boxes; `add`; contour lines for `ord_surface` (marching squares) | 900 lines |
| done | Curves: rarefaction, accumulation, Hill, GAM, power, ROC, PR, correlograms | square-root axes; bands (polygons); in `fig_panels()`, `places` and `keys` (one colour for a group in every panel) | 900 |
| done | Boxes and strips | the five numbers of a box (`stats.h` has quantiles; the hinges are R's `fivenum()`), brackets and letters, and room above the data in inches (`panel_above()`, `panel_ylim()`) | 700 |
| done | Bars, and histograms | an axis that ends at its limits (`panel_exact()`); bars with error bars, stacked, by group with brackets under the axis (`composition_barplot.c` has the layout); the breaks of a histogram | 800 |
| done | Dot charts, forests, ranks, signatures | category labels on the y axis, with headings (`ycat` of `plot_frame()`, `fig_fit_rows()` is there) | 700 |
| done | Heat maps, with dendrograms, tracks and keys | a mark `image` (a matrix of colours in a rectangle: `rasterImage()`, `imshow()`, one `<image>` or rectangles); the segments of a dendrogram (`hclust.c` has the tree); a colour key; margins of its own | 1,300 |
| done | Trees | text turned by an angle for each label (`angle` as a vector); `plot_tree.c` has the layout | 800 |
| done | Networks, circos, Venn, Euler, UpSet | limits that wait for the plot region; `v` for each label | 1,100 |
| done | `plot_ternary()` and `coda_dendrogram()`: functions that make their own data, not plots of a result | nothing new | 300 |

One worker can take a row; 4 to 8 in parallel.


## Decided by the owner (2026-12-26)

1. **The font** is Arimo 1.31: Apache-2.0, and the widths of Helvetica, which R's PDFs use, and of Arial.
2. **A bad `log`, or a `type` that doesn't apply,** is an input error of mieco's.
3. **A figure's layout is fixed** at the size it was made for: margins and type keep their size, and the data's coordinates
   follow the window.
4. **Old drawing code goes as each family lands.** Done for these four.
5. **Python's `Result.plot()` returns a `mieco.Figure`,** which draws itself as SVG; `.draw()` gives a matplotlib figure.
6. **Names of colours are each binding's own.** R's meanings are not imposed elsewhere. R looks its names up and sends hexadecimal
   (`core_colors()`), so `"green"` is `#00FF00` there, and all 657 names work. The core itself knows the 148 names of CSS, which SVG has: for the
   command line, for whoever calls it from C, and for Python, where they are matplotlib's too (`_plot.py` has matplotlib read its other
   ways to write a colour: `"C0"`, `"tab:blue"`, `"k"`, a tuple). The two tables differ in four colours: gray (R `#BEBEBE`, CSS `#808080`), green (`#00FF00`, `#008000`),
   maroon (`#B03060`, `#800000`) and purple (`#A020F0`, `#800080`). The core also reads `grey0` to `grey100`, which CSS doesn't have.
7. **The C program gets `plot_*` commands as families land.** Every plot is drawn from the result alone: `.plots` lists the kinds and
   types, `.plot(x, type, args, device)` makes the figure, `.svg(figure)` the file. What isn't in a result file and must
   be given: `coords` for `dbmem()`'s map, and the metadata table (`data`) where `groups` names a column. `add = TRUE` needs a plot to draw over,
   and `plot_frequency()` has no result object: neither is for a file. (It is a command since 2026-12-31, of a table.)


## Open decisions, each with a recommendation

1. **The names with a dot.** *When the C program draws*, `plot_scatter` becomes a function of the
   core's that a user can name, with its arguments in a table as the others'.
2. *(Done 2026-12-30, the owner asked: `save_plot(x, file, type, width, height, dpi, format, ...)`, `R/save_plot.r`; R's names of colours; any `dpi` of at least 1 within the PNG limits.)* **A function of R's that saves a figure by the core** (`save_plot(x, file, width, height, dpi, ...)`): the same PDF, PNG or SVG on every machine,
   also where R has no cairo, and the same as the command line's and Python's. All of it is there but the export and its help. *Yes, if R users ask for
   it:* `pdf()` and `png()` do for most. Its colours should then be R's by name, unlike the command line's.
3. *(Done 2026-12-31, the owner asked: all five.)* **Tools in Galaxy, and modules of nf-core, for the five that draw a table.** The figure is the main output
   (SVG, PDF or PNG with its dpi, width and height), and the table that is drawn the second: `common.draws()`, `drawing_part()` of `galaxy_tools.py`, `SUFFIX`
   of `nfcore_modules.py`; [packaging.md](packaging.md), 3 and 4.
