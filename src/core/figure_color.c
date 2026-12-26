// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Colours in a figure (figure.h): palettes for groups, gradients for numbers.
// The tables are those of R/plot.r and R/palettes.r (mieco's own R code), which
// say whose colours they are.
//
// The colours of hcl_color() follow the CIE's definition of L*u*v* (1976) in
// polar form and sRGB (IEC 61966-2-1); the palettes made of them, the formulas
// of Zeileis, Hornik & Murrell (2009, Computational Statistics & Data Analysis
// 53:3259) and Zeileis et al. (2020, Journal of Statistical Software 96:1), with
// the parameters that hcl_palettes() of the R package colorspace (BSD-3) prints.
// Written from what is generally known of these formulas, with no source open;
// they give the colours of R's hcl.colors(), which the tests compare.

#include "figure.h"

//======================================================
// "#RRGGBB" or "#RRGGBBAA".
//======================================================
static const char *hex_of (const int c[4]) {
  return c[3] == 255 ? mi_text("#%02X%02X%02X", c[0], c[1], c[2]) : mi_text("#%02X%02X%02X%02X", c[0], c[1], c[2], c[3]);
}

static int hex_digit (char c) {
  return c >= '0' && c <= '9' ? c - '0' : c >= 'A' && c <= 'F' ? c - 'A' + 10 : c >= 'a' && c <= 'f' ? c - 'a' + 10 : -1;
}

// The names that figures are often given, as X11 and R have them.
static const struct { const char *name, *hex; } NAMES[] = {
  { "black", "#000000" }, { "white", "#FFFFFF" }, { "red", "#FF0000" }, { "green", "#00FF00" }, { "blue", "#0000FF" },
  { "cyan", "#00FFFF" }, { "magenta", "#FF00FF" }, { "yellow", "#FFFF00" }, { "grey", "#BEBEBE" }, { "gray", "#BEBEBE" },
  { "orange", "#FFA500" }, { "brown", "#A52A2A" }, { "pink", "#FFC0CB" }, { "purple", "#A020F0" }, { "navy", "#000080" },
  { "gold", "#FFD700" }, { "tomato", "#FF6347" }, { "salmon", "#FA8072" }, { "tan", "#D2B48C" }, { "violet", "#EE82EE" },
  { "firebrick", "#B22222" }, { "steelblue", "#4682B4" }, { "turquoise", "#40E0D0" }, { "darkgreen", "#006400" },
  { "forestgreen", "#228B22" }, { "darkred", "#8B0000" }, { "darkblue", "#00008B" }, { "darkorange", "#FF8C00" },
  { "skyblue", "#87CEEB" }, { "lightblue", "#ADD8E6" }, { "royalblue", "#4169E1" }, { "maroon", "#B03060" },
  { "transparent", "#FFFFFF00" }, { NULL, NULL }
};

static int read_color (const char *s, int c[4]) {
  c[3] = 255;
  if (s[0] != '#') {
    if ((strncmp(s, "grey", 4) == 0 || strncmp(s, "gray", 4) == 0) && s[4] >= '0' && s[4] <= '9') {
      char *end;
      long  k = strtol(s + 4, &end, 10);
      if (*end || k > 100) return 0;
      c[0] = c[1] = c[2] = (int) (k * 2.55 + 0.5);
      return 1;
    }
    for (int k = 0; NAMES[k].name; k++) if (strcmp(NAMES[k].name, s) == 0) return read_color(NAMES[k].hex, c);
    return 0;
  }
  size_t n = strlen(s + 1);
  int    d = n == 3 || n == 4 ? 1 : 2;
  if (n != 3 && n != 4 && n != 6 && n != 8) return 0;
  for (size_t k = 0; k < n / (size_t) d; k++) {
    int a = hex_digit(s[1 + (int) k * d]), b = hex_digit(s[d + (int) k * d]);
    if (a < 0 || b < 0) return 0;
    c[k] = 16 * a + b;
  }
  return 1;
}

const char *fig_color (const char *s) {
  int c[4];
  return s && read_color(s, c) ? hex_of(c) : NULL;
}

const char *fig_fade (const char *color, double alpha) {
  int c[4];
  if (!color || !read_color(color, c)) return NULL;
  c[3] = (int) (c[3] * alpha + 0.5);
  return hex_of(c);
}


//======================================================
// Hue, chroma and luminance.
//======================================================
static const char *hcl_color (double h, double c, double l) {
  const double U = 0.1978398, V = 0.4683363;   // Of white (D65).
  int rgb[4] = { 0, 0, 0, 255 };
  h *= M_PI / 180;
  if (l > 0) {
    double Y = l > 7.999592 ? pow((l + 16) / 116, 3) : l / 903.3;
    double u = c * cos(h) / (13 * l) + U, v = c * sin(h) / (13 * l) + V;
    double X = 9 * Y * u / (4 * v), Z = -X / 3 - 5 * Y + 3 * Y / v;
    double lin[3] = {
       3.240479 * X - 1.537150 * Y - 0.498535 * Z,
      -0.969256 * X + 1.875992 * Y + 0.041556 * Z,
       0.055648 * X - 0.204043 * Y + 1.057311 * Z };
    for (int k = 0; k < 3; k++) {
      double x = lin[k] > 0.00304 ? 1.055 * pow(lin[k], 1 / 2.4) - 0.055 : 12.92 * lin[k];
      rgb[k]   = (int) (255 * (x < 0 ? 0 : x > 1 ? 1 : x) + 0.5);
    }
  }
  return hex_of(rgb);
}

typedef struct { const char *name; int diverging, backwards; double h1, h2, c1, c2, l1, l2, p1, p2, cmax; } hcl_t;
static const hcl_t HCL[] = {
  { "viridis", 0, 0, 300, 75, 40, 95, 15, 90, 1.0, 1.1, 0 },
  { "ylorrd",  0, 1, 5, 85, 75, 40, 25, 99, 1.6, 1.3, 180 },
  { "ylgnbu",  0, 1, 270, 90, 40, 25, 15, 99, 2.0, 1.5, 90 },
  { "blues",   0, 1, 245, 245, 50, 0, 20, 98, 0.8, 1.4, 75 },
  { "bluered", 1, 0, 255, 12, 50, 0, 20, 97, 1.0, 1.3, 80 },
  { NULL, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 }
};

// The colour i of the way (1: the dark end) along a sequential palette.
static const char *hcl_at (const hcl_t *p, double i, double h1, double h2) {
  double t = pow(i, p->p1), c;
  if (p->cmax > 0) {
    // Up to cmax and down again, in two straight lines that meet at j.
    double j = 1 / (1 + fabs(p->cmax - p->c1) / fabs(p->cmax - p->c2));
    c = t <= j ? p->c2 - (p->c2 - p->cmax) * t / j : p->cmax - (p->cmax - p->c1) * (t - j) / (1 - j);
  }
  else c = p->c2 - (p->c2 - p->c1) * t;
  return hcl_color(h2 - (h2 - h1) * i, c, p->l2 - (p->l2 - p->l1) * pow(i, p->p2));
}

static const char *hcl_step (const hcl_t *p, int k, int n) {
  if (!p->diverging) return hcl_at(p, n > 1 ? 1 - (double) k / (n - 1) : 1, p->h1, p->h2);
  double x = n > 1 ? 1 - 2.0 * k / (n - 1) : 0;
  return hcl_at(p, fabs(x), x >= 0 ? p->h1 : p->h2, x >= 0 ? p->h1 : p->h2);
}


//======================================================
// Palettes.
//======================================================
const char **fig_palette (int k) {
  // Okabe & Ito's (2008), for up to 8 groups; no larger palette can be told
  // apart by everyone: then even hues ("Dark 3").
  static const char *const SAFE[] = { "#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7", "#F0E442", "#000000" };
  const char **out = (const char **) mi_alloc((size_t) (k > 0 ? k : 1), sizeof(char *));
  for (int i = 0; i < k; i++) out[i] = k <= 8 ? SAFE[i] : hcl_color(360.0 * i / k, 80, 60);
  return out;
}

// Crameri's scientific colour maps and ColorBrewer's single hues, 9 steps each.
static const struct { const char *name, *hex; } GRADIENTS[] = {
  { "acton", "2D204C4F3D697659859E6592C36C99D48CB1D3A5C4D9C5D8E5E5F0" },
  { "bamako", "003F4C144C402A5933426A255F7D13868D02B8A525E3C960FFE599" },
  { "batlow", "0019590E395F215A5F4C724C7F8033BF9038F39E71FDB3B4F9CCF9" },
  { "bilbao", "FFFFFFD2D2D2C0BAA5B3A779AB8B66A16C59974C4B7226264C0000" },
  { "buda", "B200B2B22D9BBA4C90C56986CC847ED39F77DABD70E3DA68FFFF66" },
  { "davos", "2C194C2644773469AF5984BF7C9AB4A1B3AAC7CD9EE6E6BFFFFFFF" },
  { "devon", "2B194C27386B26588D3C6FB9788BD9ACA6EDC7C3F3E3E0F8FFFFFF" },
  { "hawaii", "8C0172922C54964C3E9A6D279B951B89BB486BD38C66E7D2B2F2FD" },
  { "imola", "1933B22547A7305D9D3E708D52857F70A37791C36DBDE566FFFF66" },
  { "lajolla", "FFFFCCF9E98DF2C559E99D52E0744FC24C4A873E394B2B1A191900" },
  { "lapaz", "190C652136822B5A993E7CA56598A496A493C5AC8AF8D0B7FFF2F2" },
  { "nuuk", "04598C2A63805276847F9092A4A699B7B790C4C482DDDD86FEFEB2" },
  { "oslo", "0000000C1D2F153C5F265C954C7CC57797CA9FAEC8CBCCD0FFFFFF" },
  { "tokyo", "190D334D1F507A466F8A6B7E908B8694AC909FCE99D2F7B9FFFFD8" },
  { "turku", "0000002626254B473E706A529A8C66C99F7EEBA597FEC4C3FFE5E5" },
  { "reds", "FFF5F0FEE0D2FCBBA1FC9272FB6A4AEF3B2CCB181DA50F1567000D" },
  { "oranges", "FFF5EBFEE6CEFDD0A2FDAE6BFD8D3CF16913D94801A636037F2704" },
  { "greens", "F7FCF5E5F5E0C7E9C0A1D99B74C47641AB5D238B45006D2C00441B" },
  { "purples", "FCFBFDEFEDF5DADAEBBCBDDC9E9AC8807DBA6A51A354278F3F007D" },
  { "grays", "FFFFFFF0F0F0D9D9D9BDBDBD969696737373525252252525000000" },
  { "bam", "65024BA4428BD07EBBECC5E1F6F1F0D7E7C08CB4644B802E0D4C00" },
  { "berlin", "9EB0FF519FD227678513303E180C093F12007A321BBB6C60FFACAC" },
  { "broc", "2C194C284B7D5D83A9A8BED1EDF1ECD8D8AB9E9E655E5D2F262600" },
  { "cork", "2C194C284A7D5A82A8A5BAD0E5EDECADCFB16BA8703F772D434C01" },
  { "lisbon", "E5E5FF90A6CC406A9715334F161919433F277F784CC0B986FFFFD8" },
  { "roma", "7E1900A0621CC0A439E3E086D1ECC879D4D9479AC53165AD1A3399" },
  { "tofino", "DED8FF879DD83E5E9A1D2C4A0C14131B3B1F37723B7BB268DAE59A" },
  { "vanimo", "FFCDFDCD78BD923E80401B371A15132935165170267EAC45BEFDA5" },
  { "vik", "00126001437F2D7CA591BCD1EAECE9D3BF95AF893D854B00601200" },
  { NULL, NULL }
};

// The gradient that `s` names, in any case and with or without "-": its number,
// that of HCL below 0 (from -1), or 0 for none.
static int gradient_of (const char *s) {
  if (!s) return 0;
  if (*s == '-') s++;
  char low[16];
  size_t n = strlen(s);
  if (!n || n >= sizeof(low)) return 0;
  for (size_t k = 0; k <= n; k++) low[k] = (char) (s[k] >= 'A' && s[k] <= 'Z' ? s[k] - 'A' + 'a' : s[k]);
  for (int k = 0; HCL[k].name; k++)       if (strcmp(HCL[k].name, low) == 0) return -k - 1;
  for (int k = 0; GRADIENTS[k].name; k++) if (strcmp(GRADIENTS[k].name, low) == 0) return k + 1;
  return 0;
}

int fig_is_gradient (const char *s) { return gradient_of(s) != 0; }

const char **fig_gradient (const char *const *colors, int n_colors, int n) {
  const char **out  = (const char **) mi_alloc((size_t) n, sizeof(char *));
  int          id   = n_colors == 1 ? gradient_of(colors[0]) : 0, back = id && colors[0][0] == '-';
  if (id < 0) {
    const hcl_t *p = &HCL[-id - 1];
    if (p->backwards) back = !back;
    for (int k = 0; k < n; k++) out[back ? n - 1 - k : k] = hcl_step(p, k, n);
    return out;
  }
  int  m    = id ? 9 : n_colors;
  int *ramp = (int *) mi_alloc((size_t) (m > 0 ? 4 * m : 4), sizeof(int));
  for (int k = 0; k < m; k++)
    if (!(id ? read_color(mi_text("#%.6s", GRADIENTS[id - 1].hex + 6 * (back ? 8 - k : k)), ramp + 4 * k)
             : colors[k] && read_color(colors[k], ramp + 4 * k))) return NULL;
  if (m < 1) return NULL;
  for (int k = 0; k < n; k++) {
    double x = n > 1 ? (k == n - 1 ? 1 : k * (1.0 / (n - 1))) : 0;
    int    a = 0, b, c[4] = { 0, 0, 0, 255 };
    while (a < m - 2 && x >= (a + 1.0) / (m - 1)) a++;
    b = m > 1 ? a + 1 : a;
    double x0 = m > 1 ? (double) a / (m - 1) : 0, by = m > 1 ? (x - x0) / ((double) b / (m - 1) - x0) : 0;
    // (Cut, not rounded: so colorRampPalette() has them, last bits and all.)
    for (int j = 0; j < 3; j++) {
      double from = ramp[4 * a + j] / 255.0, to = ramp[4 * b + j] / 255.0;
      c[j] = (int) ((by == 1 ? to : from + (to - from) * by) * 255);
    }
    out[k] = hex_of(c);
  }
  return out;
}
