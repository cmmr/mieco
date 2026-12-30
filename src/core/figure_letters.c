// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The font of figures in PDF and PNG files, and lines of text as its letters
// (figure_file.h). New code, of TrueType's tables as Apple and Microsoft describe them, of
// zlib's format as RFC 1950 does, and of base 64 as RFC 4648 does.

#include "figure_file.h"
#include "gzip.h"


//======================================================
// The font's tables.
//======================================================
static int digit64 (char c) {
  return c >= 'A' && c <= 'Z' ? c - 'A' : c >= 'a' && c <= 'z' ? c - 'a' + 26 : c >= '0' && c <= '9' ? c - '0' + 52 : c == '+' ? 62 : c == '/' ? 63 : -1;
}

void fig_fonts (fig_fonts_t *f) {
  memset(f, 0, sizeof *f);
  char    *zipped = (char *) mi_alloc((size_t) FIG_FONT_ROWS, 90);
  size_t   n = 0, size = 0;
  uint32_t v = 0;
  int      bits = 0;
  for (int r = 0; r < FIG_FONT_ROWS; r++) for (const char *c = FIG_FONT[r]; *c && *c != '='; c++) {
    v     = (v << 6 | (uint32_t) digit64(*c)) & 0xFFFFFF;
    bits += 6;
    if (bits >= 8) { bits -= 8; zipped[n++] = (char) (v >> bits & 255); }
  }
  const unsigned char *b = (const unsigned char *) mi_gunzip(zipped, n, &n);
  for (int t = 0; t < FIG_N_TABLES; t++) for (int bold = 0; bold < 2; bold++) {
    if (b) f->font[bold].table[t] = b + size;
    f->font[bold].n[t] = (size_t) FIG_FONT_SIZES[t][bold];
    size += (size_t) FIG_FONT_SIZES[t][bold];
  }
  if (!b || n != size) mi_error("Internal error: the font of figures is damaged."); // # nocov
  for (int bold = 0; bold < 2; bold++) {
    fig_font_t *own = &f->font[bold];
    own->n_glyphs = fig_u16(own->table[FIG_MAXP], 4);
    own->at       = (size_t *) mi_alloc((size_t) own->n_glyphs + 1, sizeof(size_t));
    own->at[0]    = 0;
    for (int g = 0; g < own->n_glyphs; g++) own->at[g + 1] = own->at[g] + (size_t) fig_u16(own->table[FIG_LOCA], 2 * (size_t) g);
  }
}

double fig_advance (const fig_font_t *f, int g) {
  int n = fig_u16(f->table[FIG_HHEA], 34);   // (The last width is of all glyphs after it, too.)
  return fig_u16(f->table[FIG_HMTX], 4 * (size_t) (g < n ? g : n - 1));
}

// The glyph of a code point, or -1.
static int glyph_of (const fig_font_t *f, int code) {
  if (code > 0xFFFF) return -1;
  const unsigned char *b = f->table[FIG_CMAP];
  size_t n = (size_t) fig_u16(b, 6), ends = 14, starts = ends + n + 2, deltas = starts + n, offsets = deltas + n;
  for (size_t k = 0; k < n; k += 2) {
    if (fig_u16(b, ends + k) < code) continue;
    int start = fig_u16(b, starts + k), offset = fig_u16(b, offsets + k), g;
    if (start > code) return -1;
    if (!offset) g = code;
    else {
      g = fig_u16(b, offsets + k + (size_t) offset + 2 * (size_t) (code - start));
      if (!g) return -1;
    }
    g = (g + fig_u16(b, deltas + k)) & 0xFFFF;
    return g ? g : -1;
  }
  return -1;
}

const unsigned char *fig_glyph_bytes (const fig_font_t *f, int g, size_t *n) {
  *n = f->at[g + 1] - f->at[g];
  return f->table[FIG_GLYF] + f->at[g];
}

int fig_glyph_part (const fig_font_t *f, int g, size_t *at, int *part, int *dx, int *dy) {
  size_t n;
  const unsigned char *b = fig_glyph_bytes(f, g, &n);
  if (!n || fig_i16(b, 0) >= 0 || *at >= n) return 0;
  size_t p     = *at ? *at : 10;
  int    flags = fig_u16(b, p);
  *part = fig_u16(b, p + 2);
  // (Bit 0: the two numbers are of two bytes; bit 5: more parts follow.)
  if (flags & 1) { *dx = fig_i16(b, p + 4); *dy = fig_i16(b, p + 6); p += 8; }
  else           { *dx = (signed char) b[p + 4]; *dy = (signed char) b[p + 5]; p += 6; }
  *at = flags & 32 ? p : n;
  return 1;
}

static void simple_outline (const fig_font_t *f, int g, double dx, double dy, const fig_outline_t *to, void *ctx) {
  size_t n;
  const unsigned char *b = fig_glyph_bytes(f, g, &n);
  if (!n) return;
  int nc = fig_i16(b, 0);
  if (nc <= 0) return;
  size_t ends = 10;
  int    m    = fig_u16(b, ends + 2 * (size_t) (nc - 1)) + 1;
  size_t p    = ends + 2 * (size_t) nc;
  p += 2 + (size_t) fig_u16(b, p);        // The instructions.

  // The points: whether each is on the curve, then x, then y, as steps from the one before.
  unsigned char *flag = (unsigned char *) mi_alloc((size_t) m, 1);
  double        *at   = (double *) mi_alloc(2 * (size_t) m, sizeof(double));
  for (int k = 0; k < m; ) {
    unsigned char v = b[p++];
    int again = v & 8 ? b[p++] : 0;
    for (; again >= 0 && k < m; again--) flag[k++] = v;
  }
  for (int d = 0; d < 2; d++) {
    int v = 0, brief = d ? 4 : 2, same = d ? 32 : 16;
    for (int k = 0; k < m; k++) {
      if (flag[k] & brief) { int s = b[p++]; v += flag[k] & same ? s : -s; }
      else if (!(flag[k] & same)) { v += fig_i16(b, p); p += 2; }
      at[2 * k + d] = v + (d ? dy : dx);
    }
  }
  for (int c = 0, from = 0; c < nc; c++) {
    int last = fig_u16(b, ends + 2 * (size_t) c), len = last - from + 1;
    // Between two points off the curve is one on it, half way.
#define ON(k)    (flag[from + (k) % len] & 1)
#define AT(k, d) (at[2 * (from + (k) % len) + (d)])
    if (len > 1) {
      int first = 0;
      while (first < len && !ON(first)) first++;
      double x, y;
      if (first < len) { x = AT(first, 0); y = AT(first, 1); }
      else             { first = 0; x = (AT(0, 0) + AT(len - 1, 0)) / 2; y = (AT(0, 1) + AT(len - 1, 1)) / 2; first = len - 1; }
      to->move(ctx, x, y);
      for (int k = 1; k <= len; k++) {
        int i = first + k;
        if (ON(i)) { to->line(ctx, NULL, AT(i, 0), AT(i, 1)); continue; }
        double c2[2] = { AT(i, 0), AT(i, 1) };
        if (k == len) { to->line(ctx, c2, x, y); break; }
        if (ON(i + 1)) { to->line(ctx, c2, AT(i + 1, 0), AT(i + 1, 1)); k++; }
        else to->line(ctx, c2, (c2[0] + AT(i + 1, 0)) / 2, (c2[1] + AT(i + 1, 1)) / 2);
      }
    }
#undef ON
#undef AT
    from = last + 1;
  }
}

void fig_glyph_outline (const fig_font_t *f, int g, const fig_outline_t *to, void *ctx) {
  size_t at = 0;
  int    part, dx, dy, parts = 0;
  while (fig_glyph_part(f, g, &at, &part, &dx, &dy)) { simple_outline(f, part, dx, dy, to, ctx); parts++; }
  if (!parts) simple_outline(f, g, 0, 0, to, ctx);
}


//======================================================
// Strings.
//======================================================
// The next part of a line that is written in one way (`rise`: of the line's size), as
// figure_svg.c has them; 0 at the end.
typedef struct { const char *s, *end; double size, rise; int slanted; const char *at; int slant; } part_t;
static int next_part (part_t *p, const char *end, int markup) {
  p->size = 1;
  p->rise = 0;
  while (p->at < end) {
    const char *t = p->at;
    if (markup && *t == '*') { p->slant = !p->slant; p->at++; continue; }
    p->slanted = p->slant;
    if (markup && (*t == '_' || *t == '^') && t + 1 < end && t[1] == '{') {
      const char *to = t + 2;
      while (to < end && *to != '}') to++;
      if (to == end) { p->at = end; return 0; }
      p->s    = t + 2;
      p->end  = to;
      p->size = 0.7;
      p->rise = *t == '_' ? -0.175 : 0.35;
      p->at   = to + 1;
      return 1;
    }
    p->s = t++;
    while (t < end && !(markup && (*t == '*' || ((*t == '_' || *t == '^') && t + 1 < end && t[1] == '{')))) t++;
    p->end = p->at = t;
    return 1;
  }
  return 0;
}

// A letter that the font lacks: up to 8 are named.
static void note_lack (fig_fonts_t *f, int code, const char *s, size_t n) {
  for (int k = 0; k < f->n_lacks && k < 8; k++) if (f->seen[k] == code) return;
  if (f->n_lacks++ >= 8) return;
  f->seen[f->n_lacks - 1] = code;
  if (f->n_lacks > 1) mi_text_adds(&f->lacks, ", ");
  mi_text_add(&f->lacks, s, n);
}
const char *fig_lacks (fig_fonts_t *f) {
  if (!f->n_lacks) return NULL;
  if (f->n_lacks > 8) mi_text_adds(&f->lacks, ", ...");
  return mi_text_end(&f->lacks);
}

void fig_letters (fig_fonts_t *f, const fig_string_t *t, void (*draw)(void *ctx, const fig_letters_t *l), void *ctx) {
  const char *s = t->text;
  size_t      most = strlen(s) + 1;
  int        *code = (int *) mi_alloc(2 * most, sizeof(int)), *glyph = code + most;
  int         bold = t->font == 2 || t->font == 4;
  const fig_font_t *font = &f->font[bold];
  for (int k = 0; k < t->n; k++) {
    size_t len = strcspn(s, "\n");
    double x   = 0;
    // First how wide the line is, then its letters.
    for (int pass = t->h != 0 ? 0 : 1; pass < 2; pass++) {
      part_t p;
      memset(&p, 0, sizeof p);
      p.at = s;
      x    = pass ? t->x - t->h * x : 0;
      while (next_part(&p, s + len, t->markup)) {
        fig_letters_t l = { 0, code, glyph, bold, p.slanted || t->font >= 3, 1, x, t->y + k * t->leading - p.rise * t->size, p.size * t->size };
        for (const char *c = p.s; c < p.end; ) {
          size_t m = 1;
          while (c + m < p.end && ((unsigned char) c[m] & 0xC0) == 0x80) m++;
          int    v    = fig_code(c) < 0x20 ? 0x20 : fig_code(c);   // (As the SVG has them.)
          int    g    = glyph_of(font, v);
          double wide = fig_char_width(v, bold);
          if (g < 0) {
            // A letter that the font lacks is a box as wide as was reckoned, by itself.
            if (pass && l.n) draw(ctx, &l);
            if (pass) note_lack(f, v, c, m);
            if (pass && wide > 0) {
              fig_letters_t box = l;
              box.n       = 1;
              box.x       = x;
              box.slanted = 0;
              box.stretch = wide / fig_advance(font, 0);
              code[0]     = v;
              glyph[0]    = 0;
              draw(ctx, &box);
            }
            l.n = 0;
          }
          else { code[l.n] = v; glyph[l.n++] = g; }
          x += wide * l.size / FIG_EM;
          if (g < 0) l.x = x;
          c += m;
        }
        if (pass && l.n) draw(ctx, &l);
      }
    }
    s += len + (s[len] != 0);
  }
}


//======================================================
// Bytes and colours.
//======================================================
static void put_text (void *ctx, const char *s, size_t n) { mi_text_add((mi_text_t *) ctx, s, n); }

void fig_zlib (const char *s, size_t n, mi_text_t *out) {
  // (A gzipped file has the same data, between 10 bytes of its own and 8.)
  mi_text_t t  = { NULL, 0, 0 };
  mi_out_t  to = { put_text, &t };
  mi_gz_t  *z  = mi_gz_new(&to);
  mi_gz_put(z, s, n);
  mi_gz_end(z);
  mi_text_add(out, "\x78\x01", 2);
  mi_text_add(out, t.s + 10, t.n - 18);
  uint32_t a = 1, b = 0;
  for (size_t k = 0; k < n; ) {
    // (5552: as many as can be added before b no longer fits.)
    for (size_t m = n - k < 5552 ? n : k + 5552; k < m; k++) { a += (unsigned char) s[k]; b += a; }
    a %= 65521;
    b %= 65521;
  }
  char sum[4] = { (char) (b >> 8), (char) (b & 255), (char) (a >> 8), (char) (a & 255) };
  mi_text_add(out, sum, 4);
}

void fig_rgba (const char *color, int rgba[4]) {
  unsigned long v = strtoul(color + 1, NULL, 16);
  if (strlen(color) < 9) v = v << 8 | 255;
  for (int k = 0; k < 4; k++) rgba[k] = (int) (v >> (24 - 8 * k) & 255);
}


//======================================================
// Files by the name of their format.
//======================================================
int fig_file_format (const char *name) {
  static const char NAMES[3][4] = { "svg", "pdf", "png" };
  for (int k = 0; k < 3; k++) {
    int j = 0;
    while (j < 3 && (name[j] == NAMES[k][j] || name[j] == NAMES[k][j] - 'a' + 'A')) j++;
    if (j == 3 && !name[j]) return k;
  }
  return -1;
}

const char *fig_file (const mi_node *figure, int format, double dpi, size_t *n, const char **lacks) {
  *lacks = NULL;
  if (format == FIG_FILE_PDF) return fig_pdf(figure, n, lacks);
  if (format == FIG_FILE_PNG) return fig_png(figure, dpi, n, lacks);
  const char *s = fig_svg(figure);
  *n = strlen(s);
  return s;
}
