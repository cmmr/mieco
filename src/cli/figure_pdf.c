// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// A figure as PDF 1.4 (draw.h): the numbers of its lines and shapes are those
// of the SVG, in points from the page's upper left corner. Text is text, in the
// font's letters that the figure has. From the text of ISO 32000-1; no time and no
// name of the user are in the file, so the same figure is the same bytes.

#include "draw.h"
#include "version.h"

#include <stdio.h>

#define UNDER 0.3   // Points.

typedef struct {
  mi_text_t   out;                    // The file,
  size_t     *at;                     // and where each object begins in it.
  int         n_objects, cap;
  mi_text_t   page;                   // What the page draws.
  double      w, h, region[4];
  const char *title;
  int         clipped;
  int         alpha[2], outer[2];     // Of what is filled and of lines, now, and when the
  char        used[2][256];           // clipped part is over; and those that there are.
  mi_text_t   images;                 // The pictures' names and objects.
  cli_fonts_t fonts;
  int        *code[2];                // By font and glyph, the letter that it is; -1: not used.
} pdf_t;


//======================================================
// Text of the format's.
//======================================================
static void put (mi_text_t *t, const char *fmt, ...) MI_PRINTF(2, 3);
static void put (mi_text_t *t, const char *fmt, ...) {
  char    buf[512];
  va_list ap;
  va_start(ap, fmt);
  int n = mi_vsnprintf(buf, sizeof buf, fmt, ap);
  va_end(ap);
  mi_text_add(t, buf, (size_t) (n < 0 ? 0 : n < (int) sizeof buf ? n : (int) sizeof buf - 1));
}

// A number with a space after it: to a hundredth, as the SVG's, or to `digits`.
static void num_to (mi_text_t *t, double x, int digits) {
  char   buf[40];
  double e = digits == 2 ? 100 : 1e6;
  x = fabs(x) < 1e7 ? floor(x * e + 0.5) / e : x > 0 ? 1e7 : -1e7;
  int n = snprintf(buf, sizeof buf, "%.*f", digits, x == 0 ? 0 : x);
  while (buf[n - 1] == '0') n--;
  if (buf[n - 1] == '.') n--;
  buf[n++] = ' ';
  mi_text_add(t, buf, (size_t) n);
}
static void num (mi_text_t *t, double x) { num_to(t, x, 2); }
static void nums (mi_text_t *t, double a, double b) { num(t, a); num(t, b); }

// A code point in UTF-16, as hexadecimal digits.
static void hex16 (mi_text_t *t, int c) {
  if (c > 0xFFFF) put(t, "%04X%04X", 0xD800 + ((c - 0x10000) >> 10), 0xDC00 + ((c - 0x10000) & 0x3FF));
  else            put(t, "%04X", c);
}
static void string16 (mi_text_t *t, const char *s) {
  put(t, "<FEFF");
  while (*s) {
    hex16(t, fig_code(s));
    for (s++; ((unsigned char) *s & 0xC0) == 0x80; s++) { }
  }
  put(t, ">");
}


//======================================================
// The file's objects.
//======================================================
// A number for an object that is written later; and its beginning.
static int new_object (pdf_t *p) {
  if (p->n_objects + 1 >= p->cap) {
    int     cap  = p->cap ? 2 * p->cap : 32;
    size_t *more = (size_t *) mi_alloc((size_t) cap, sizeof(size_t));
    if (p->cap) memcpy(more, p->at, (size_t) p->cap * sizeof(size_t));
    p->at  = more;
    p->cap = cap;
  }
  p->at[++p->n_objects] = 0;
  return p->n_objects;
}
static void begin (pdf_t *p, int id) {
  p->at[id] = p->out.n;
  put(&p->out, "%d 0 obj\n", id);
}
static void end (pdf_t *p) { put(&p->out, "\nendobj\n"); }

// An object of bytes, compressed; `more`: what else its dictionary has.
static void stream (pdf_t *p, int id, const char *more, const char *s, size_t n) {
  mi_text_t z = { NULL, 0, 0 };
  cli_zlib(s, n, &z);
  begin(p, id);
  put(&p->out, "<<");
  mi_text_adds(&p->out, more);
  put(&p->out, " /Filter /FlateDecode /Length %lu>>\nstream\n", (unsigned long) z.n);
  mi_text_add(&p->out, z.s, z.n);
  put(&p->out, "\nendstream");
  end(p);
}


//======================================================
// The pen.
//======================================================
// The colour of what is filled (0) or of lines (1).
static void color_of (pdf_t *p, int line, const char *color) {
  int v[4];
  cli_rgba(color, v);
  for (int k = 0; k < 3; k++) put(&p->page, "%.4g ", v[k] / 255.0);
  put(&p->page, line ? "RG\n" : "rg\n");
  if (p->alpha[line] == v[3]) return;
  p->alpha[line] = v[3];
  p->used[line][v[3]] = 1;
  put(&p->page, "/%c%d gs\n", line ? 'L' : 'A', v[3]);
}

static void put_path (mi_text_t *t, const fig_path_t *path) {
  const double *at = path->at;
  for (const char *o = path->op; *o; o++) {
    if (*o == 'Z') { put(t, "h\n"); continue; }
    if (*o != 'O') { nums(t, at[0], at[1]); put(t, *o == 'M' ? "m\n" : "l\n"); at += 2; continue; }
    // (A quarter of a circle is a cubic curve, to 3 parts in 10,000 of the radius.)
    static const double Q[4][2] = { { -1, 0 }, { 0, -1 }, { 1, 0 }, { 0, 1 } };
    double x = at[0], y = at[1], r = at[2], c = 0.5522847498 * r;
    nums(t, x - r, y);
    put(t, "m\n");
    for (int k = 0; k < 4; k++) {
      const double *a = Q[k], *b = Q[(k + 1) % 4];
      nums(t, x + r * a[0] + c * b[0], y + r * a[1] + c * b[1]);
      nums(t, x + r * b[0] + c * a[0], y + r * b[1] + c * a[1]);
      nums(t, x + r * b[0], y + r * b[1]);
      put(t, "c\n");
    }
    put(t, "h\n");
    at += 4;
  }
}

// A path, or (NULL) the rectangle r, painted.
static void inked (pdf_t *p, const fig_path_t *path, const double r[4], const fig_ink_t *ink) {
  mi_text_t *t = &p->page;
  if (ink->fill) color_of(p, 0, ink->fill);
  if (ink->stroke) {
    color_of(p, 1, ink->stroke);
    num(t, ink->width);
    put(t, "w\n");
    if (ink->n_dash) {
      put(t, "[");
      for (int k = 0; k < ink->n_dash; k++) num(t, ink->dash[k]);
      put(t, "] 0 d\n");
    }
    if (ink->butt) put(t, "0 J\n");
  }
  // (A line that is seen through lies over what is filled, whose edge is seen under it; in
  // one step the format has it in place of that.)
  int both = ink->fill && ink->stroke, twice = both && p->alpha[1] < 255;
  for (int k = 0; k < 1 + twice; k++) {
    if (!ink->fill && !ink->stroke) return;
    if (path) put_path(t, path);
    else { nums(t, r[0], r[1]); nums(t, r[2], r[3]); put(t, "re\n"); }
    put(t, both && !twice ? "B\n" : ink->fill && !k ? "f\n" : "S\n");
  }
  if (ink->stroke && ink->n_dash) put(t, "[] 0 d\n");
  if (ink->stroke && ink->butt)   put(t, "1 J\n");
}

static void pdf_page (void *ctx, double w, double h, const char *title, const char *background) {
  pdf_t *p = (pdf_t *) ctx;
  p->w     = w;
  p->h     = h;
  p->title = title ? title : "";
  // (Downwards from the top, with round ends and corners.)
  put(&p->page, "1 0 0 -1 0 ");
  num(&p->page, h);
  put(&p->page, "cm 1 J 1 j\n");
  if (background) {
    fig_ink_t ink = { background, NULL, 0, { 0, 0, 0, 0 }, 0, 0, 0 };
    double    all[4] = { 0, 0, w, h };
    inked(p, NULL, all, &ink);
  }
}

static void pdf_panel (void *ctx, const double *region) {
  if (region) memcpy(((pdf_t *) ctx)->region, region, 4 * sizeof(double));
}

static void pdf_group (void *ctx, const char *role, int clip) {
  pdf_t *p = (pdf_t *) ctx;
  (void) role;
  p->clipped = clip;
  if (!clip) return;
  memcpy(p->outer, p->alpha, sizeof p->alpha);
  put(&p->page, "q ");
  nums(&p->page, p->region[0], p->region[1]);
  nums(&p->page, p->region[2], p->region[3]);
  put(&p->page, "re W n\n");
}
static void pdf_group_end (void *ctx) {
  pdf_t *p = (pdf_t *) ctx;
  if (!p->clipped) return;
  put(&p->page, "Q\n");
  memcpy(p->alpha, p->outer, sizeof p->alpha);
}

static void pdf_path (void *ctx, const fig_path_t *path, const fig_ink_t *ink) { inked((pdf_t *) ctx, path, NULL, ink); }
static void pdf_rect (void *ctx, double x, double y, double w, double h, const fig_ink_t *ink) {
  double r[4] = { x, y, w, h };
  // (A cell reaches under those drawn after it: where two only touch, readers show the
  // paper between them.)
  if (ink->crisp && ink->fill && strlen(ink->fill) < 9) {
    if (ink->crisp & 2) r[2] += UNDER;
    if (ink->crisp & 4) { r[1] -= UNDER; r[3] += UNDER; }
  }
  inked((pdf_t *) ctx, NULL, r, ink);
}

// Cells as a picture whose colours are a list, the first of them none.
static void pdf_image (void *ctx, const fig_cells_t *c) {
  pdf_t     *p    = (pdf_t *) ctx;
  size_t     all  = c->nx * c->ny;
  char      *v    = (char *) mi_alloc(2 * all, 1), *clear = v + all;
  int        seen = 0, *rgba = (int *) mi_alloc(4 * (size_t) (c->k + 1), sizeof(int)), id = new_object(p);
  char       size[128];
  mi_text_t  more = { NULL, 0, 0 };
  snprintf(size, sizeof size, " /Type /XObject /Subtype /Image /Width %lu /Height %lu /BitsPerComponent 8", (unsigned long) c->nx, (unsigned long) c->ny);
  put(&more, "%s /ColorSpace [/Indexed /DeviceRGB %d <", size, c->k);
  for (int k = 0; k <= c->k; k++) {
    int *w = rgba + 4 * k;
    if (k && c->color[k - 1]) cli_rgba(c->color[k - 1], w); else { w[0] = w[1] = w[2] = 255; w[3] = 0; }
    put(&more, "%02X%02X%02X", (unsigned) w[0], (unsigned) w[1], (unsigned) w[2]);
  }
  put(&more, ">]");
  // (From the top row down.)
  for (size_t j = 0; j < c->ny; j++) for (size_t i = 0; i < c->nx; i++) {
    int    q  = c->cell[i + c->nx * (c->ny - 1 - j)];
    size_t to = i + c->nx * j;
    if (q == MI_NA_INT || q < 1 || q > c->k) q = 0;
    v[to]     = (char) q;
    clear[to] = (char) rgba[4 * q + 3];
    seen     |= rgba[4 * q + 3] < 255;
  }
  if (seen) {
    int mask = new_object(p);
    stream(p, mask, mi_text("%s /ColorSpace /DeviceGray", size), clear, all);
    put(&more, " /SMask %d 0 R", mask);
  }
  stream(p, id, mi_text_end(&more), v, all);
  put(&p->images, " /P%d %d 0 R", id, id);
  if (p->alpha[0] != 255) { p->alpha[0] = 255; p->used[0][255] = 1; put(&p->page, "/A255 gs\n"); }
  put(&p->page, "q ");
  nums(&p->page, c->w, 0);
  nums(&p->page, 0, -c->h);
  nums(&p->page, c->x, c->y + c->h);
  put(&p->page, "cm /P%d Do Q\n", id);
}


//======================================================
// Text.
//======================================================
typedef struct { pdf_t *p; const fig_string_t *t; } string_t;

static void put_letters (void *ctx, const cli_letters_t *l) {
  pdf_t              *p = ((string_t *) ctx)->p;
  const fig_string_t *t = ((string_t *) ctx)->t;
  double a = t->turned ? t->angle * M_PI / 180 : 0, c = cos(a), s = sin(a), lean = l->slanted ? CLI_SLANT : 0;
  if (l->stretch != 1) { put(&p->page, "/Span <</ActualText "); put(&p->page, "<FEFF"); hex16(&p->page, l->code[0]); put(&p->page, ">"); put(&p->page, ">> BDC\n"); }
  put(&p->page, "/F%d ", l->bold);
  num(&p->page, l->size);
  put(&p->page, "Tf ");
  // (The letters' own upwards is the page's downwards turned.)
  num_to(&p->page, l->stretch * c, 6);
  num_to(&p->page, -l->stretch * s, 6);
  num_to(&p->page, lean * c - s, 6);
  num_to(&p->page, -lean * s - c, 6);
  nums(&p->page, t->x0 + l->x * c + l->y * s, t->y0 - l->x * s + l->y * c);
  put(&p->page, "Tm <");
  for (int k = 0; k < l->n; k++) {
    int g = l->glyph[k];
    put(&p->page, "%04X", (unsigned) g);
    if (p->code[l->bold][g] < 0) p->code[l->bold][g] = l->code[k];
  }
  put(&p->page, "> Tj\n");
  if (l->stretch != 1) put(&p->page, "EMC\n");
}

static void pdf_text (void *ctx, const fig_string_t *t) {
  pdf_t   *p = (pdf_t *) ctx;
  string_t s = { p, t };
  color_of(p, 0, t->color);
  if (t->halo > 0) { color_of(p, 1, t->color); num(&p->page, t->halo); put(&p->page, "w\n"); }
  put(&p->page, "BT %d Tr\n", t->halo > 0 ? 2 : 0);
  cli_letters(&p->fonts, t, put_letters, &s);
  put(&p->page, "ET\n");
}


//======================================================
// A font: the letters that the figure has, as a TrueType
// file of its own with the glyphs' numbers kept.
//======================================================
static void be16 (mi_text_t *t, unsigned v) { char b[2] = { (char) (v >> 8 & 255), (char) (v & 255) }; mi_text_add(t, b, 2); }
static void be32 (mi_text_t *t, uint32_t v) { be16(t, v >> 16); be16(t, v & 65535); }
static void set32 (char *b, uint32_t v) { for (int k = 0; k < 4; k++) b[k] = (char) (v >> (24 - 8 * k) & 255); }

static uint32_t sum32 (const char *b, size_t n) {
  uint32_t s = 0;
  for (size_t k = 0; k < n; k++) s += (uint32_t) (unsigned char) b[k] << (24 - 8 * (k % 4));
  return s;
}

static mi_text_t font_file (const cli_font_t *f, const int *code) {
  static const char *const NAMES[] = { "glyf", "head", "hhea", "hmtx", "loca", "maxp" };   // (By their bytes.)
  mi_text_t part[6], out = { NULL, 0, 0 };
  char     *keep = (char *) mi_alloc((size_t) f->n_glyphs, 1);
  memset(part, 0, sizeof part);
  memset(keep, 0, (size_t) f->n_glyphs);
  for (int g = 0; g < f->n_glyphs; g++) if (!g || code[g] >= 0) {
    size_t at = 0;
    int    of, dx, dy;
    keep[g] = 1;
    while (cli_glyph_part(f, g, &at, &of, &dx, &dy)) keep[of] = 1;
  }
  for (int g = 0; g < f->n_glyphs; g++) {
    size_t               n;
    const unsigned char *b = cli_glyph_bytes(f, g, &n);
    be32(&part[4], (uint32_t) part[0].n);
    if (!keep[g]) continue;
    mi_text_add(&part[0], (const char *) b, n);
    while (part[0].n % 4) mi_text_add(&part[0], "", 1);
  }
  be32(&part[4], (uint32_t) part[0].n);
  for (int k = 1; k < 6; k++) if (k != 4) {
    size_t n, at = cli_font_table(f, NAMES[k], &n);
    mi_text_add(&part[k], (const char *) f->b + at, n);
  }
  set32(part[1].s + 8, 0);                              // The whole file's sum, below; and
  part[1].s[50] = 0; part[1].s[51] = 1;                 // the places in `loca` are of 4 bytes.
  be32(&out, 0x00010000);
  be16(&out, 6); be16(&out, 64); be16(&out, 2); be16(&out, 32);
  size_t at = 12 + 16 * 6, head = 0;
  for (int k = 0; k < 6; k++) {
    mi_text_adds(&out, NAMES[k]);
    be32(&out, sum32(part[k].s, part[k].n));
    be32(&out, (uint32_t) at);
    be32(&out, (uint32_t) part[k].n);
    if (k == 1) head = at;
    at += (part[k].n + 3) / 4 * 4;
  }
  for (int k = 0; k < 6; k++) {
    mi_text_add(&out, part[k].s, part[k].n);
    while (out.n % 4) mi_text_add(&out, "", 1);
  }
  set32(out.s + head + 8, 0xB1B0AFBAu - sum32(out.s, out.n));
  return out;
}

static int put_font (pdf_t *p, int bold) {
  const cli_font_t *f    = &p->fonts.font[bold];
  const int        *code = p->code[bold];
  const char       *name = bold ? "MIECOB+Arimo-Bold" : "MIECOP+Arimo";
  int       font = new_object(p), kid = new_object(p), about = new_object(p), file = new_object(p), map = new_object(p);
  double    em   = 1000 / CLI_EM;
  mi_text_t b    = font_file(f, code), m = { NULL, 0, 0 };
  stream(p, file, mi_text(" /Length1 %lu", (unsigned long) b.n), b.s, b.n);

  // Which letter each glyph is, for who copies text or searches in it.
  put(&m, "/CIDInit /ProcSet findresource begin\n12 dict begin\nbegincmap\n/CIDSystemInfo <</Registry (Adobe) /Ordering (UCS) /Supplement 0>> def\n"
          "/CMapName /Adobe-Identity-UCS def\n");
  put(&m, "/CMapType 2 def\n1 begincodespacerange\n<0000> <FFFF>\nendcodespacerange\n");
  int left = 0, block = 0;
  for (int g = 1; g < f->n_glyphs; g++) left += code[g] >= 0;
  for (int g = 1; g < f->n_glyphs; g++) if (code[g] >= 0) {
    if (!block) { block = left < 100 ? left : 100; put(&m, "%d beginbfchar\n", block); }
    put(&m, "<%04X> <", (unsigned) g);
    hex16(&m, code[g]);
    put(&m, ">\n");
    left--;
    if (!--block) put(&m, "endbfchar\n");
  }
  put(&m, "endcmap\nCMapName currentdict /CMap defineresource pop\nend\nend\n");
  stream(p, map, "", m.s, m.n);

  begin(p, about);
  put(&p->out, "<</Type /FontDescriptor /FontName /%s /Flags 4 /ItalicAngle 0 /StemV %d /FontBBox [", name, bold ? 138 : 80);
  for (int k = 0; k < 4; k++) num(&p->out, em * cli_i16(f, f->head + 36 + 2 * (size_t) k));
  put(&p->out, "] /Ascent ");
  num(&p->out, em * cli_i16(f, f->hhea + 4));
  put(&p->out, "/Descent ");
  num(&p->out, em * cli_i16(f, f->hhea + 6));
  put(&p->out, "/CapHeight 688 /FontFile2 %d 0 R>>", file);
  end(p);

  begin(p, kid);
  put(&p->out, "<</Type /Font /Subtype /CIDFontType2 /BaseFont /%s /CIDSystemInfo <</Registry (Adobe) /Ordering (Identity) /Supplement 0>> /FontDescriptor %d 0 R /CIDToGIDMap /Identity /W [", name, about);
  for (int g = 0; g < f->n_glyphs; g++) if (!g || code[g] >= 0) { put(&p->out, "%d [", g); num(&p->out, em * cli_advance(f, g)); put(&p->out, "] "); }
  put(&p->out, "]>>");
  end(p);

  begin(p, font);
  put(&p->out, "<</Type /Font /Subtype /Type0 /BaseFont /%s /Encoding /Identity-H /DescendantFonts [%d 0 R] /ToUnicode %d 0 R>>", name, kid, map);
  end(p);
  return font;
}


//======================================================
// The file: its page, fonts, and where all of it is.
//======================================================
static void pdf_end (void *ctx) {
  pdf_t    *p = (pdf_t *) ctx;
  int       content = new_object(p), catalog = new_object(p), pages = new_object(p), page = new_object(p), info = new_object(p);
  mi_text_t res = { NULL, 0, 0 };
  stream(p, content, "", p->page.s, p->page.n);
  put(&res, "/Font <<");
  for (int bold = 0; bold < 2; bold++) {
    int any = 0;
    for (int g = 0; g < p->fonts.font[bold].n_glyphs; g++) any |= p->code[bold][g] >= 0;
    if (any) put(&res, " /F%d %d 0 R", bold, put_font(p, bold));
  }
  put(&res, ">> /ExtGState <<");
  for (int line = 0; line < 2; line++) for (int v = 0; v < 256; v++) if (p->used[line][v]) put(&res, " /%c%d <</%s %.4g>>", line ? 'L' : 'A', v, line ? "CA" : "ca", v / 255.0);
  put(&res, ">> /XObject <<");
  if (p->images.n) mi_text_add(&res, p->images.s, p->images.n);
  put(&res, ">>");

  begin(p, page);
  put(&p->out, "<</Type /Page /Parent %d 0 R /MediaBox [0 0 ", pages);
  nums(&p->out, p->w, p->h);
  put(&p->out, "] /Contents %d 0 R /Resources <<", content);
  mi_text_add(&p->out, res.s, res.n);
  put(&p->out, ">>>>");
  end(p);
  begin(p, pages);
  put(&p->out, "<</Type /Pages /Kids [%d 0 R] /Count 1>>", page);
  end(p);
  begin(p, catalog);
  put(&p->out, "<</Type /Catalog /Pages %d 0 R>>", pages);
  end(p);
  begin(p, info);
  put(&p->out, "<</Producer (mieco %s) /Title ", MIECO_VERSION);
  string16(&p->out, p->title);
  put(&p->out, ">>");
  end(p);

  size_t xref = p->out.n;
  put(&p->out, "xref\n0 %d\n0000000000 65535 f \n", p->n_objects + 1);
  for (int k = 1; k <= p->n_objects; k++) put(&p->out, "%010lu 00000 n \n", (unsigned long) p->at[k]);
  put(&p->out, "trailer\n<</Size %d /Root %d 0 R /Info %d 0 R>>\nstartxref\n%lu\n%%%%EOF\n", p->n_objects + 1, catalog, info, (unsigned long) xref);
}

const char *cli_pdf (const mi_node *figure, size_t *n, const char **lacks) {
  static const fig_pen_t PEN = { pdf_page, pdf_panel, pdf_group, pdf_group_end, pdf_path, pdf_rect, pdf_text, pdf_image, pdf_end };
  pdf_t *p = (pdf_t *) mi_alloc(1, sizeof(pdf_t));
  memset(p, 0, sizeof *p);
  p->alpha[0] = p->alpha[1] = 255;
  cli_fonts(&p->fonts);
  for (int bold = 0; bold < 2; bold++) {
    int m = p->fonts.font[bold].n_glyphs;
    p->code[bold] = (int *) mi_alloc((size_t) m, sizeof(int));
    for (int g = 0; g < m; g++) p->code[bold][g] = -1;
  }
  // (A comment of bytes above 127 says that the file is no text.)
  mi_text_adds(&p->out, "%PDF-1.4\n%\xE2\xE3\xCF\xD3\n");
  fig_draw(figure, &PEN, p);
  *n     = p->out.n;
  *lacks = cli_lacks(&p->fonts);
  return p->out.s;
}
