// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Figures as files: SVG, PDF and PNG, without a graphics device or another
// library. All three are pens of fig_draw() (figure.h), so what PDF and PNG have lies
// where the SVG has it. The formats are PDF 1.4 (ISO 32000-1), PNG
// (ISO/IEC 15948) and TrueType.
//
//   figure_svg.c       SVG, whose text is in the fonts of whatever shows it
//   figure_pdf.c       PDF: text is text, and the font's letters in use are in the file
//   figure_png.c       PNG: the shapes drawn, with smooth edges
//   figure_letters.c   the font, lines of text as letters in their places, and fig_file()
//   figure_font.c      the font's bytes (written by data-raw/figure_widths.py)
//   call_plot.c        the entry of mi_call(): .figure_file

#ifndef MIECO_FIGURE_FILE_H
#define MIECO_FIGURE_FILE_H

#include "figure.h"

enum { FIG_FILE_SVG, FIG_FILE_PDF, FIG_FILE_PNG };
// The one that "svg", "pdf" or "png" names, in letters of either case; -1: none.
int fig_file_format(const char *name);

// The figure as a file: its bytes, *n of them. `dpi`: pixels to the inch, of a PNG.
// `lacks`: the letters that the font lacks ("a, b"), which PDF and PNG have as boxes or not
// at all, for a message; NULL for none.
const char *fig_file(const mi_node *figure, int format, double dpi, size_t *n, const char **lacks);
const char *fig_pdf(const mi_node *figure, size_t *n, const char **lacks);
const char *fig_png(const mi_node *figure, double dpi, size_t *n, const char **lacks);
// The pixels of a page of w by h, `scale` to each of these: 0 when that is too many for a
// PNG (fig_png() refuses it), whose limits are these.
int fig_png_size(double w, double h, double scale, double pixels[2]);
#define FIG_PNG_LIMITS "at most 32767 on a side, and 268 million in all"


//======================================================
// The font: Arimo, plain and bold, the characters that
// figure_widths.c measures. Its tables are those of a
// TrueType file but `loca`, as the lengths of the glyphs,
// and `cmap`, of which there is the part in the form 4.
//======================================================
enum { FIG_GLYF, FIG_HEAD, FIG_HHEA, FIG_HMTX, FIG_LOCA, FIG_MAXP, FIG_CMAP, FIG_N_TABLES };

// figure_font.c: the tables of both, one of each after the other (plain, bold), gzipped, in
// base 64; and how long each is.
extern const char FIG_FONT[][121];
extern const int  FIG_FONT_ROWS;
extern const int  FIG_FONT_SIZES[FIG_N_TABLES][2];

typedef struct {
  const unsigned char *table[FIG_N_TABLES];
  size_t               n[FIG_N_TABLES];
  size_t              *at;                 // Where each glyph begins in `glyf`, and where the last ends.
  int                  n_glyphs;
} fig_font_t;

static inline int fig_u16 (const unsigned char *b, size_t at) { return b[at] << 8 | b[at + 1]; }
static inline int fig_i16 (const unsigned char *b, size_t at) { int v = fig_u16(b, at); return v > 32767 ? v - 65536 : v; }

// How far the next letter is from it, in units of the font.
double fig_advance(const fig_font_t *f, int g);
// The bytes of glyph g, *n of them (0: it is blank).
const unsigned char *fig_glyph_bytes(const fig_font_t *f, int g, size_t *n);
// The parts of a glyph made of others: the next one from `at` (0 at first), moved by dx and
// dy; 0 when there is none, or no more.
int fig_glyph_part(const fig_font_t *f, int g, size_t *at, int *part, int *dx, int *dy);

// The outline of a glyph, in units of the font (EM to the type's size), y upwards:
// closed curves of lines (`c` NULL) and of parabolas with the control point c.
#define FIG_EM 2048.0
typedef struct {
  void (*move)(void *ctx, double x, double y);
  void (*line)(void *ctx, const double *c, double x, double y);
} fig_outline_t;
void fig_glyph_outline(const fig_font_t *f, int g, const fig_outline_t *to, void *ctx);

// How far letters that are slanted lean: Arimo's own italics by 12 degrees too. (The italics
// are the plain letters slanted: their widths are the same.)
#define FIG_SLANT 0.2126

// Letters that are written in one way: n of them, by code point and glyph, the first at
// (x, y) of the string's own place. One that the font lacks is alone, as glyph 0 (a box),
// made as wide as the figure was laid out for by `stretch`.
typedef struct {
  int         n;
  const int  *code, *glyph;
  int         bold, slanted;
  double      stretch, x, y, size;
} fig_letters_t;

typedef struct {
  fig_font_t font[2];                      // Plain, bold.
  mi_text_t  lacks;                        // Letters that it lacks, "a, b".
  int        seen[8], n_lacks;
} fig_fonts_t;
void fig_fonts(fig_fonts_t *f);
const char *fig_lacks(fig_fonts_t *f);     // Of fig_pdf() and fig_png().

// Calls draw() with every piece of a string of the figure's.
void fig_letters(fig_fonts_t *f, const fig_string_t *t, void (*draw)(void *ctx, const fig_letters_t *l), void *ctx);

// The n bytes compressed as zlib's streams are (RFC 1950), added to `out`.
void fig_zlib(const char *s, size_t n, mi_text_t *out);

// "#RRGGBB" or "#RRGGBBAA" as four numbers up to 255.
void fig_rgba(const char *color, int rgba[4]);

#endif
