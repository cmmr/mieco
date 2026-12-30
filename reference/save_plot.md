# Save a Plot as a PDF, PNG or SVG File

`save_plot()` draws a mieco result as
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) does, into a
file. mieco writes the file itself, with no graphics device: the same
file on every machine, also where R was built without cairo, and the
same as the one that mieco's command line (`--plot`) and its Python
package write.
[`grDevices::pdf()`](https://rdrr.io/r/grDevices/pdf.html),
[`grDevices::png()`](https://rdrr.io/r/grDevices/png.html) and R's other
devices work with
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) too, and are
the way to other formats or to several plots on a page.

## Usage

``` r
save_plot(
  x,
  file,
  type = NULL,
  width = 7,
  height = 7,
  dpi = 150,
  format = NULL,
  ...
)
```

## Arguments

- x:

  A mieco result.

- file:

  The file's path. Its ending (`.pdf`, `.png` or `.svg`) chooses the
  format when `format` is `NULL`.

- type:

  The plot, as in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html): one of
  `attr(x, ".mieco")$plots`, or `NULL` for the result's default.

- width, height:

  The size of the figure, in inches. Default: 7 by 7.

- dpi:

  For a PNG file, its pixels to the inch. Default: `150`, for a screen.
  Use `300` for print, and `600` for line art that a journal asks for at
  that resolution; any value of at least 1 is taken, while the image has
  at most 32,767 pixels on a side and 268 million in all (27 by 27
  inches at 600). PDF and SVG files are vector drawings, sharp at any
  size, and ignore `dpi`.

- format:

  `"pdf"`, `"png"` or `"svg"`. Default: `NULL`, by the ending of `file`.

- ...:

  Arguments for the `plot_*()` function, as in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

`file`, invisibly.

## Letters and symbols

A PDF or PNG file is drawn with a font that mieco carries (Arimo), which
has the Latin, Greek and Cyrillic alphabets and the symbols common in
scientific text: the multiplication, plus-minus, minus and degree signs,
the micro sign, comparisons (less or equal, not equal, almost equal),
infinity, the square root, sum, product, integral, partial differential
and increment signs, per mille, primes, daggers, the bullet, arrows,
degrees Celsius, the angstrom, the female and male signs, fractions, and
superscript and subscript digits. A letter that the font lacks (East
Asian text, say) is drawn as a box, with a warning. An SVG file holds
the text itself, so it shows any letter that the viewer's fonts have.

## See also

[`plot.mieco()`](https://cmmr.github.io/mieco/reference/plot.mieco.md);
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md) for
the `plot_*()` functions.

## Examples

``` r
    ord <- pcoa(bray(iris[, 1:4]))

    file <- tempfile(fileext = '.png')
    save_plot(ord, file, groups = 'Species', data = iris, dpi = 300)

    file <- tempfile(fileext = '.pdf')
    save_plot(ord, file, width = 5, height = 4, main = 'Iris, PCoA')
```
