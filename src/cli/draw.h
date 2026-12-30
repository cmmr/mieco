// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Figures as PDF and PNG: pens of the core's fig_draw() (figure.h), so what they
// draw lies where the SVG has it. Of the standards' own descriptions: PDF 1.4
// (ISO 32000-1), PNG (ISO/IEC 15948), TrueType (Apple's and Microsoft's
// specifications of its tables). They take nothing from the program but
// this header, so that they could be the core's.
//
//   letters.c      the font, and lines of text as letters in their places
//   figure_pdf.c   PDF: text is text, and the font's letters in use are in the file
//   figure_png.c   PNG: the shapes drawn, with smooth edges

#ifndef MIECO_DRAW_H
#define MIECO_DRAW_H

#include "figure.h"

// The file's bytes, *n of them. `lacks`: the letters that the font lacks, for a
// message, or NULL for none.
const char *cli_pdf(const mi_node *figure, size_t *n, const char **lacks);
const char *cli_png(const mi_node *figure, double dpi, size_t *n, const char **lacks);
// The pixels of a page of w by h, `scale` to each of these; an input error for too many.
void cli_png_size(double w, double h, double scale, int *nx, int *ny);


//======================================================
// The font: Arimo, plain and bold, as the tables of
// src/core/figure_widths.c measure it (src/cli/fonts/,
// data-raw/figure_widths.py).
//======================================================
typedef struct {
  const unsigned char *b;                  // The file.
  size_t               n;
  size_t               cmap, glyf, head, hmtx, loca, maxp, hhea;   // Where its tables are.
  int                  n_glyphs;
} cli_font_t;

int cli_u16(const cli_font_t *f, size_t at);
int cli_i16(const cli_font_t *f, size_t at);
size_t cli_u32(const cli_font_t *f, size_t at);
// The place of a table by name, and its length.
size_t cli_font_table(const cli_font_t *f, const char *name, size_t *length);
// How far the next letter is from it, in units of the font.
double cli_advance(const cli_font_t *f, int g);
// The bytes of glyph g, *n of them (0: it is blank).
const unsigned char *cli_glyph_bytes(const cli_font_t *f, int g, size_t *n);
// The parts of a glyph made of others: the next one from `at` (0 at first), moved by dx and
// dy; 0 when there is none, or no more.
int cli_glyph_part(const cli_font_t *f, int g, size_t *at, int *part, int *dx, int *dy);

// The outline of a glyph, in units of the font (EM to the type's size), y upwards:
// closed curves of lines (`c` NULL) and of parabolas with the control point c.
#define CLI_EM 2048.0
typedef struct {
  void (*move)(void *ctx, double x, double y);
  void (*line)(void *ctx, const double *c, double x, double y);
} cli_outline_t;
void cli_glyph_outline(const cli_font_t *f, int g, const cli_outline_t *to, void *ctx);

// How far letters that are slanted lean: Arimo's own italics by 12 degrees too. (The italics
// are the plain letters slanted: their widths are the same.)
#define CLI_SLANT 0.2126

// Letters that are written in one way: n of them, by code point and glyph, the first at
// (x, y) of the string's own place. One that the font lacks is alone, as glyph 0 (a box),
// made as wide as the figure was laid out for by `stretch`.
typedef struct {
  int         n;
  const int  *code, *glyph;
  int         bold, slanted;
  double      stretch, x, y, size;
} cli_letters_t;

typedef struct {
  cli_font_t font[2];                      // Plain, bold.
  mi_text_t  lacks;                        // Letters that it lacks, "a, b".
  int        seen[8], n_lacks;
} cli_fonts_t;
void cli_fonts(cli_fonts_t *f);
const char *cli_lacks(cli_fonts_t *f);     // Of cli_pdf() and cli_png().

// Calls draw() with every piece of a string of the figure's.
void cli_letters(cli_fonts_t *f, const fig_string_t *t, void (*draw)(void *ctx, const cli_letters_t *l), void *ctx);

// The n bytes compressed as zlib's streams are (RFC 1950), added to `out`.
void cli_zlib(const char *s, size_t n, mi_text_t *out);

// "#RRGGBB" or "#RRGGBBAA" as four numbers up to 255.
void cli_rgba(const char *color, int rgba[4]);

#endif
