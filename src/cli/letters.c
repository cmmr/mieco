// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The font of figures in PDF and PNG files, and lines of text as its letters
// (draw.h). New code, of TrueType's tables as Apple and Microsoft describe them, and of
// zlib's format as RFC 1950 does.

#include "draw.h"
#include "gzip.h"

// The files of src/cli/fonts/ (CMakeLists.txt makes these).
extern const unsigned char cli_font_plain[], cli_font_bold[];
extern const unsigned long cli_font_plain_size, cli_font_bold_size;


//======================================================
// The font's tables.
//======================================================
int cli_u16 (const cli_font_t *f, size_t at) { return f->b[at] << 8 | f->b[at + 1]; }
int cli_i16 (const cli_font_t *f, size_t at) { int v = cli_u16(f, at); return v > 32767 ? v - 65536 : v; }
size_t cli_u32 (const cli_font_t *f, size_t at) { return (size_t) cli_u16(f, at) << 16 | (size_t) cli_u16(f, at + 2); }

size_t cli_font_table (const cli_font_t *f, const char *name, size_t *length) {
  for (int k = 0, n = cli_u16(f, 4); k < n; k++) {
    size_t at = 12 + 16 * (size_t) k;
    if (memcmp(f->b + at, name, 4) != 0) continue;
    if (length) *length = cli_u32(f, at + 12);
    return cli_u32(f, at + 8);
  }
  mi_error("Internal error: the font has no table %s.", name); // # nocov
}

static void open_font (cli_font_t *f, const unsigned char *b, size_t n) {
  f->b    = b;
  f->n    = n;
  f->glyf = cli_font_table(f, "glyf", NULL);
  f->head = cli_font_table(f, "head", NULL);
  f->hhea = cli_font_table(f, "hhea", NULL);
  f->hmtx = cli_font_table(f, "hmtx", NULL);
  f->loca = cli_font_table(f, "loca", NULL);
  f->maxp = cli_font_table(f, "maxp", NULL);
  f->n_glyphs = cli_u16(f, f->maxp + 4);
  // The table of characters in the form 4, of code points to U+FFFF.
  size_t cmap = cli_font_table(f, "cmap", NULL);
  f->cmap = 0;
  for (int k = 0, m = cli_u16(f, cmap + 2); k < m; k++) {
    size_t at = cmap + cli_u32(f, cmap + 4 + 8 * (size_t) k + 4);
    if (cli_u16(f, at) == 4) f->cmap = at;
  }
}

void cli_fonts (cli_fonts_t *f) {
  memset(f, 0, sizeof *f);
  open_font(&f->font[0], cli_font_plain, cli_font_plain_size);
  open_font(&f->font[1], cli_font_bold,  cli_font_bold_size);
}

double cli_advance (const cli_font_t *f, int g) {
  int n = cli_u16(f, f->hhea + 34);   // (The last width is of all glyphs after it, too.)
  return cli_u16(f, f->hmtx + 4 * (size_t) (g < n ? g : n - 1));
}

// The glyph of a code point, or -1.
static int glyph_of (const cli_font_t *f, int code) {
  if (code > 0xFFFF) return -1;
  size_t n = (size_t) cli_u16(f, f->cmap + 6), ends = f->cmap + 14, starts = ends + n + 2, deltas = starts + n, offsets = deltas + n;
  for (size_t k = 0; k < n; k += 2) {
    if (cli_u16(f, ends + k) < code) continue;
    int start = cli_u16(f, starts + k), offset = cli_u16(f, offsets + k), g;
    if (start > code) return -1;
    if (!offset) g = code;
    else {
      g = cli_u16(f, offsets + k + (size_t) offset + 2 * (size_t) (code - start));
      if (!g) return -1;
    }
    g = (g + cli_u16(f, deltas + k)) & 0xFFFF;
    return g ? g : -1;
  }
  return -1;
}

const unsigned char *cli_glyph_bytes (const cli_font_t *f, int g, size_t *n) {
  int    wide = cli_i16(f, f->head + 50);   // How `loca` is written.
  size_t k    = (size_t) g;
  size_t from = wide ? cli_u32(f, f->loca + 4 * k) : 2 * (size_t) cli_u16(f, f->loca + 2 * k);
  size_t to   = wide ? cli_u32(f, f->loca + 4 * k + 4) : 2 * (size_t) cli_u16(f, f->loca + 2 * k + 2);
  *n = to - from;
  return f->b + f->glyf + from;
}

int cli_glyph_part (const cli_font_t *f, int g, size_t *at, int *part, int *dx, int *dy) {
  size_t n, from = (size_t) (cli_glyph_bytes(f, g, &n) - f->b);
  if (!n || cli_i16(f, from) >= 0 || *at >= n) return 0;
  size_t p     = from + (*at ? *at : 10);
  int    flags = cli_u16(f, p);
  *part = cli_u16(f, p + 2);
  // (Bit 0: the two numbers are of two bytes; bit 5: more parts follow.)
  if (flags & 1) { *dx = cli_i16(f, p + 4); *dy = cli_i16(f, p + 6); p += 8; }
  else           { *dx = (signed char) f->b[p + 4]; *dy = (signed char) f->b[p + 5]; p += 6; }
  *at = flags & 32 ? p - from : n;
  return 1;
}

static void simple_outline (const cli_font_t *f, int g, double dx, double dy, const cli_outline_t *to, void *ctx) {
  size_t n, p = (size_t) (cli_glyph_bytes(f, g, &n) - f->b);
  if (!n) return;
  int nc = cli_i16(f, p);
  if (nc <= 0) return;
  size_t ends = p + 10;
  int    m    = cli_u16(f, ends + 2 * (size_t) (nc - 1)) + 1;
  p = ends + 2 * (size_t) nc;
  p += 2 + (size_t) cli_u16(f, p);        // The instructions.

  // The points: whether each is on the curve, then x, then y, as steps from the one before.
  unsigned char *flag = (unsigned char *) mi_alloc((size_t) m, 1);
  double        *at   = (double *) mi_alloc(2 * (size_t) m, sizeof(double));
  for (int k = 0; k < m; ) {
    unsigned char v = f->b[p++];
    int again = v & 8 ? f->b[p++] : 0;
    for (; again >= 0 && k < m; again--) flag[k++] = v;
  }
  for (int d = 0; d < 2; d++) {
    int v = 0, brief = d ? 4 : 2, same = d ? 32 : 16;
    for (int k = 0; k < m; k++) {
      if (flag[k] & brief) { int s = f->b[p++]; v += flag[k] & same ? s : -s; }
      else if (!(flag[k] & same)) { v += cli_i16(f, p); p += 2; }
      at[2 * k + d] = v + (d ? dy : dx);
    }
  }
  for (int c = 0, from = 0; c < nc; c++) {
    int last = cli_u16(f, ends + 2 * (size_t) c), len = last - from + 1;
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

void cli_glyph_outline (const cli_font_t *f, int g, const cli_outline_t *to, void *ctx) {
  size_t at = 0;
  int    part, dx, dy, parts = 0;
  while (cli_glyph_part(f, g, &at, &part, &dx, &dy)) { simple_outline(f, part, dx, dy, to, ctx); parts++; }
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
static void note_lack (cli_fonts_t *f, int code, const char *s, size_t n) {
  for (int k = 0; k < f->n_lacks && k < 8; k++) if (f->seen[k] == code) return;
  if (f->n_lacks++ >= 8) return;
  f->seen[f->n_lacks - 1] = code;
  if (f->n_lacks > 1) mi_text_adds(&f->lacks, ", ");
  mi_text_add(&f->lacks, s, n);
}
const char *cli_lacks (cli_fonts_t *f) {
  if (!f->n_lacks) return NULL;
  if (f->n_lacks > 8) mi_text_adds(&f->lacks, ", ...");
  return mi_text_end(&f->lacks);
}

void cli_letters (cli_fonts_t *f, const fig_string_t *t, void (*draw)(void *ctx, const cli_letters_t *l), void *ctx) {
  const char *s = t->text;
  size_t      most = strlen(s) + 1;
  int        *code = (int *) mi_alloc(2 * most, sizeof(int)), *glyph = code + most;
  int         bold = t->font == 2 || t->font == 4;
  const cli_font_t *font = &f->font[bold];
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
        cli_letters_t l = { 0, code, glyph, bold, p.slanted || t->font >= 3, 1, x, t->y + k * t->leading - p.rise * t->size, p.size * t->size };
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
              cli_letters_t box = l;
              box.n       = 1;
              box.x       = x;
              box.slanted = 0;
              box.stretch = wide / cli_advance(font, 0);
              code[0]     = v;
              glyph[0]    = 0;
              draw(ctx, &box);
            }
            l.n = 0;
          }
          else { code[l.n] = v; glyph[l.n++] = g; }
          x += wide * l.size / CLI_EM;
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

void cli_zlib (const char *s, size_t n, mi_text_t *out) {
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

void cli_rgba (const char *color, int rgba[4]) {
  unsigned long v = strtoul(color + 1, NULL, 16);
  if (strlen(color) < 9) v = v << 8 | 255;
  for (int k = 0; k < 4; k++) rgba[k] = (int) (v >> (24 - 8 * k) & 255);
}
