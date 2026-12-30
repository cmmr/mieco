#' Save a Plot as a PDF, PNG or SVG File
#'
#' `save_plot()` draws a mieco result as [plot()] does, into a file. mieco
#' writes the file itself, with no graphics device: the same file on every
#' machine, also where R was built without cairo, and the same as the one
#' that mieco's command line (`--plot`) and its Python package write.
#' [grDevices::pdf()], [grDevices::png()] and R's other devices work with
#' [plot()] too, and are the way to other formats or to several plots on a
#' page.
#'
#' @section Letters and symbols:
#' A PDF or PNG file is drawn with a font that mieco carries (Arimo), which
#' has the Latin, Greek and Cyrillic alphabets and the symbols common in
#' scientific text: the multiplication, plus-minus, minus and degree signs,
#' the micro sign, comparisons (less or equal, not equal, almost equal),
#' infinity, the square root, sum, product, integral, partial differential
#' and increment signs, per mille, primes, daggers, the bullet, arrows,
#' degrees Celsius, the angstrom, the female and male signs, fractions, and
#' superscript and subscript digits. A letter that the font lacks (East
#' Asian text, say) is drawn as a box, with a warning. An SVG file holds the
#' text itself, so it shows any letter that the viewer's fonts have.
#'
#' @param x  A mieco result.
#'
#' @param file  The file's path. Its ending (`.pdf`, `.png` or `.svg`)
#'        chooses the format when `format` is `NULL`.
#'
#' @param type  The plot, as in [plot()]: one of `attr(x, ".mieco")$plots`,
#'        or `NULL` for the result's default.
#'
#' @param width,height  The size of the figure, in inches. Default: 7 by 7.
#'
#' @param dpi  For a PNG file, its pixels to the inch. Default: `150`, for
#'        a screen. Use `300` for print, and `600` for line art that a
#'        journal asks for at that resolution; any value of at least 1 is
#'        taken, while the image has at most 32,767 pixels on a side and
#'        268 million in all (27 by 27 inches at 600). PDF and SVG files
#'        are vector drawings, sharp at any size, and ignore `dpi`.
#'
#' @param format  `"pdf"`, `"png"` or `"svg"`. Default: `NULL`, by the
#'        ending of `file`.
#'
#' @param ...  Arguments for the `plot_*()` function, as in [plot()].
#'
#' @return `file`, invisibly.
#'
#' @seealso [plot.mieco()]; [mieco_plots] for the `plot_*()` functions.
#'
#' @export
#' @examples
#'     ord <- pcoa(bray(iris[, 1:4]))
#'
#'     file <- tempfile(fileext = '.png')
#'     save_plot(ord, file, groups = 'Species', data = iris, dpi = 300)
#'
#'     file <- tempfile(fileext = '.pdf')
#'     save_plot(ord, file, width = 5, height = 4, main = 'Iris, PCoA')
#'
save_plot <- function (x, file, type = NULL, width = 7, height = 7, dpi = 150, format = NULL, ...) {
  one <- function (v) is.numeric(v) && length(v) == 1L && is.finite(v)
  if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file))
    stop_input('`file` must be the path of a file.', arg = 'file')
  if (is.null(format)) {
    format <- tolower(sub('^.*[.]', '', basename(file)))
    if (!grepl('[.]', basename(file), fixed = FALSE) || !format %in% CLI_FIGURES)
      stop_input('`file` must end in ".pdf", ".png" or ".svg" for `format = NULL`.', arg = 'file')
  }
  else if (!is.character(format) || length(format) != 1L || !format %in% CLI_FIGURES)
    stop_input('`format` must be "pdf", "png" or "svg".', arg = 'format')
  if (!one(width)  || width  <= 0) stop_input('`width` must be a number of inches above 0.', arg = 'width')
  if (!one(height) || height <= 0) stop_input('`height` must be a number of inches above 0.', arg = 'height')
  if (!one(dpi)    || dpi    <  1) stop_input('`dpi` must be a number of at least 1.', arg = 'dpi')
  if (!is_mieco(x)) stop_input('`x` must be a mieco result.', arg = 'x')

  # (R's names of colours here, not CSS's as on the command line.)
  old <- PLOT_CORE$r_colors
  on.exit(PLOT_CORE$r_colors <- old)
  PLOT_CORE$r_colors <- TRUE
  figure <- core_page(width, height, function () plot(x, type = type, ...))
  if (is.null(figure)) stop_input('This plot can\'t be saved by `save_plot()`: draw it on one of R\'s devices, such as `pdf()`.', arg = 'type')
  made <- core_file(figure, format, dpi)

  con <- file(file, 'wb')
  on.exit(close(con), add = TRUE)
  writeBin(made$bytes, con)
  if (!is.null(made$lacks))
    warning('The font of mieco\'s PDF and PNG files lacks some letters of the figure (', made$lacks,
            '): they are boxes there, or left out. An SVG file has them, in the fonts of whatever shows it.', call. = FALSE)
  invisible(file)
}
