# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



# The named colour gradients of the plots' continuous scales (heat maps,
# numeric values on a tree, a numeric gradient of points). Each is a ramp
# of hex colours, interpolated to as many as a scale needs.
#
#   * The sequential and diverging palettes of rbiom and of atima v2, which
#     follow Crameri's scientific colour maps (via the khroma package, at 9
#     steps) and ColorBrewer's single hues (9 steps): the same names and
#     colours, so a name means the same in all three.
#   * mieco's own defaults, from base R's grDevices::hcl.colors(): "bluered"
#     ("Blue-Red 3", diverging), "ylorrd" (light yellow to dark red),
#     "ylgnbu", "blues" and "viridis" (sequential).
#
# Hard-coded, so that no package is needed for them.
GRADIENTS <- local({

  hcl <- function (name, n = 9L, rev = FALSE)
    substring(grDevices::hcl.colors(n, name, rev = rev), 2L, 7L)

  sq <- list(
    # mieco's defaults (grDevices::hcl.colors()).
    ylorrd     = hcl('YlOrRd', rev = TRUE),
    ylgnbu     = hcl('YlGnBu', rev = TRUE),
    blues      = hcl('Blues 3', rev = TRUE),
    viridis    = hcl('Viridis'),
    # Crameri's sequential maps (khroma), as rbiom and atima v2 name them.
    acton      = c("2D204C", "4F3D69", "765985", "9E6592", "C36C99", "D48CB1", "D3A5C4", "D9C5D8", "E5E5F0"),
    bamako     = c("003F4C", "144C40", "2A5933", "426A25", "5F7D13", "868D02", "B8A525", "E3C960", "FFE599"),
    batlow     = c("001959", "0E395F", "215A5F", "4C724C", "7F8033", "BF9038", "F39E71", "FDB3B4", "F9CCF9"),
    bilbao     = c("FFFFFF", "D2D2D2", "C0BAA5", "B3A779", "AB8B66", "A16C59", "974C4B", "722626", "4C0000"),
    buda       = c("B200B2", "B22D9B", "BA4C90", "C56986", "CC847E", "D39F77", "DABD70", "E3DA68", "FFFF66"),
    davos      = c("2C194C", "264477", "3469AF", "5984BF", "7C9AB4", "A1B3AA", "C7CD9E", "E6E6BF", "FFFFFF"),
    devon      = c("2B194C", "27386B", "26588D", "3C6FB9", "788BD9", "ACA6ED", "C7C3F3", "E3E0F8", "FFFFFF"),
    hawaii     = c("8C0172", "922C54", "964C3E", "9A6D27", "9B951B", "89BB48", "6BD38C", "66E7D2", "B2F2FD"),
    imola      = c("1933B2", "2547A7", "305D9D", "3E708D", "52857F", "70A377", "91C36D", "BDE566", "FFFF66"),
    lajolla    = c("FFFFCC", "F9E98D", "F2C559", "E99D52", "E0744F", "C24C4A", "873E39", "4B2B1A", "191900"),
    lapaz      = c("190C65", "213682", "2B5A99", "3E7CA5", "6598A4", "96A493", "C5AC8A", "F8D0B7", "FFF2F2"),
    nuuk       = c("04598C", "2A6380", "527684", "7F9092", "A4A699", "B7B790", "C4C482", "DDDD86", "FEFEB2"),
    oslo       = c("000000", "0C1D2F", "153C5F", "265C95", "4C7CC5", "7797CA", "9FAEC8", "CBCCD0", "FFFFFF"),
    tokyo      = c("190D33", "4D1F50", "7A466F", "8A6B7E", "908B86", "94AC90", "9FCE99", "D2F7B9", "FFFFD8"),
    turku      = c("000000", "262625", "4B473E", "706A52", "9A8C66", "C99F7E", "EBA597", "FEC4C3", "FFE5E5"),
    # ColorBrewer's single hues (9 steps), as rbiom names them.
    reds       = c("FFF5F0", "FEE0D2", "FCBBA1", "FC9272", "FB6A4A", "EF3B2C", "CB181D", "A50F15", "67000D"),
    oranges    = c("FFF5EB", "FEE6CE", "FDD0A2", "FDAE6B", "FD8D3C", "F16913", "D94801", "A63603", "7F2704"),
    greens     = c("F7FCF5", "E5F5E0", "C7E9C0", "A1D99B", "74C476", "41AB5D", "238B45", "006D2C", "00441B"),
    purples    = c("FCFBFD", "EFEDF5", "DADAEB", "BCBDDC", "9E9AC8", "807DBA", "6A51A3", "54278F", "3F007D"),
    grays      = c("FFFFFF", "F0F0F0", "D9D9D9", "BDBDBD", "969696", "737373", "525252", "252525", "000000") )

  dv <- list(
    # mieco's default (grDevices::hcl.colors()).
    bluered    = hcl('Blue-Red 3'),
    # Crameri's diverging maps (khroma), as rbiom and atima v2 name them.
    bam        = c("65024B", "A4428B", "D07EBB", "ECC5E1", "F6F1F0", "D7E7C0", "8CB464", "4B802E", "0D4C00"),
    berlin     = c("9EB0FF", "519FD2", "276785", "13303E", "180C09", "3F1200", "7A321B", "BB6C60", "FFACAC"),
    broc       = c("2C194C", "284B7D", "5D83A9", "A8BED1", "EDF1EC", "D8D8AB", "9E9E65", "5E5D2F", "262600"),
    cork       = c("2C194C", "284A7D", "5A82A8", "A5BAD0", "E5EDEC", "ADCFB1", "6BA870", "3F772D", "434C01"),
    lisbon     = c("E5E5FF", "90A6CC", "406A97", "15334F", "161919", "433F27", "7F784C", "C0B986", "FFFFD8"),
    roma       = c("7E1900", "A0621C", "C0A439", "E3E086", "D1ECC8", "79D4D9", "479AC5", "3165AD", "1A3399"),
    tofino     = c("DED8FF", "879DD8", "3E5E9A", "1D2C4A", "0C1413", "1B3B1F", "37723B", "7BB268", "DAE59A"),
    vanimo     = c("FFCDFD", "CD78BD", "923E80", "401B37", "1A1513", "293516", "517026", "7EAC45", "BEFDA5"),
    vik        = c("001260", "01437F", "2D7CA5", "91BCD1", "EAECE9", "D3BF95", "AF893D", "854B00", "601200") )

  pal <- c(sq, dv)
  data.frame(
    id     = names(pal),
    name   = names(pal),
    kind   = rep(c('sequential', 'diverging'), c(length(sq), length(dv))),
    colors = vapply(pal, function (v) paste0('#', toupper(v), collapse = ','), ''),
    stringsAsFactors = FALSE, row.names = NULL )
})

# The gradients from grDevices::hcl.colors(): drawn at any number of steps
# as it draws them, so that the defaults are the colours they were.
GRADIENT_HCL <- list(
  ylorrd = list('YlOrRd', TRUE), ylgnbu = list('YlGnBu', TRUE), blues = list('Blues 3', TRUE),
  viridis = list('Viridis', FALSE), bluered = list('Blue-Red 3', FALSE) )

# mieco's default gradients: for values on both sides of a centre
# (correlations, log fold changes, CLR values), and for others.
GRADIENT_DEFAULT <- c(diverging = 'bluered', sequential = 'ylorrd')



#' Colour Gradients for Continuous Scales
#'
#' The named colour gradients that the plots' continuous scales take as
#' `colors`: heat maps ([plot_heatmap()], [plot_abundance()]), numeric
#' values on a tree ([plot_tree()]) and a numeric gradient of points
#' ([plot_scatter()]). Give a name, such as `colors = "roma"`, or the
#' name with a `"-"` before it to reverse it (`"-roma"`); a vector of
#' colours is still taken as a ramp.
#'
#' The sequential and diverging palettes are those of rbiom and of atima
#' v2, with the same names and colours: Crameri's scientific colour maps
#' (Crameri, Shephard & Heron 2020, Nature Communications 11:5444, through
#' the khroma package) and ColorBrewer's
#' single hues. mieco's defaults are `"bluered"` (diverging, for values
#' around a centre such as correlations, log fold changes and CLR values)
#' and `"ylorrd"` (sequential, for the others), from
#' [grDevices::hcl.colors()]'s "Blue-Red 3" and "YlOrRd".
#'
#' @param kind  `"sequential"`, `"diverging"`, both (the default, `NULL`).
#'
#' @return A data frame with a row per gradient: `id` (its name, as
#'   `colors` takes it), `name`, `kind` (`"sequential"` or `"diverging"`)
#'   and `colors`, its ramp of hex colours, from the smallest value to the
#'   largest, separated by commas. The defaults come first in each kind.
#'
#' @seealso [mieco_plots]
#'
#' @export
#' @examples
#'     g <- list_gradients('diverging')
#'     g$id
#'
#'     # A preview of each.
#'     op <- par(mar = c(0.5, 5, 0.5, 0.5))
#'     image(t(seq_len(9)), col = strsplit(g$colors[[1]], ',')[[1]], axes = FALSE)
#'     par(op)
#'
#'     plot_heatmap(bray(ex_counts), colors = 'davos')
#'
list_gradients <- function (kind = NULL) {
  if (!is.null(kind) && (!is.character(kind) || !all(kind %in% c('sequential', 'diverging'))))
    stop_input('`kind` must be "sequential", "diverging", or NULL for both.', arg = 'kind')
  df <- GRADIENTS
  if (!is.null(kind)) df <- df[df$kind %in% kind, , drop = FALSE]
  rownames(df) <- NULL
  df
}


# Whether `x` names a gradient (in any case, with or without a "-" to
# reverse it).
is_gradient <- function (x) {
  is.character(x) && length(x) == 1L && !is.na(x) &&
    tolower(sub('^-', '', x)) %in% GRADIENTS$id
}


# The colours of a continuous scale, `n` of them (NULL: the ramp as it
# is): from `colors`, a gradient's name (is_gradient()) or a vector of
# colours (a ramp, interpolated); NULL for the default of `kind`
# ("diverging" or "sequential", GRADIENT_DEFAULT), or `default`, a ramp
# of the plot's own.
gradient_colors <- function (colors, n = NULL, kind = 'sequential', default = NULL, arg = 'colors') {
  ramp <- if (is.null(colors)) {
    if (!is.null(default)) default else gradient_ramp(GRADIENT_DEFAULT[[kind]])
  }
  else if (is_gradient(colors)) gradient_ramp(colors)
  else {
    ok <- (is.character(colors) || is.numeric(colors)) && length(colors) >= 1L && !anyNA(colors) &&
      all(vapply(colors, function (v) !inherits(tryCatch(grDevices::col2rgb(v), error = function (e) e), 'error'), TRUE))
    if (!ok)
      stop_input(
        '`', arg, '` must be the name of a gradient (list_gradients(): ',
        paste0('"', utils::head(GRADIENTS$id, 6), '"', collapse = ', '), ', ...), ',
        'with "-" before it to reverse it, or colours.', arg = arg )
    colors
  }
  if (is.null(n)) return (ramp)
  name <- if (is.null(colors) && is.null(default)) GRADIENT_DEFAULT[[kind]] else if (is_gradient(colors)) colors
  if (!is.null(name)) {
    h <- GRADIENT_HCL[[tolower(sub('^-', '', name))]]
    if (!is.null(h)) return (grDevices::hcl.colors(n, h[[1L]], rev = xor(h[[2L]], startsWith(name, '-'))))
  }
  if (length(ramp) == 1L) ramp <- c(ramp, ramp)
  grDevices::colorRampPalette(ramp)(n)
}


# The colours of a heat map's scale: `n` steps of a gradient (`colors` a
# name, or NULL for the default of `kind`), or `colors` as given, a ramp
# of colours, for the scale to divide.
scale_colors <- function (colors, n, kind = 'sequential', name = GRADIENT_DEFAULT[[kind]], arg = 'colors') {
  if (is.null(colors)) colors <- name
  if (is_gradient(colors)) gradient_colors(colors, n, kind, arg = arg)
  else gradient_colors(colors, arg = arg)
}


# A gradient's ramp of colours, reversed for a name that starts with "-".
gradient_ramp <- function (name) {
  rev_ <- startsWith(name, '-')
  id   <- tolower(sub('^-', '', name))
  v    <- strsplit(GRADIENTS$colors[match(id, GRADIENTS$id)], ',', fixed = TRUE)[[1L]]
  if (rev_) rev(v) else v
}
