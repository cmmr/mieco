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

// The 148 names of colours of CSS (W3C, CSS Color Module Level 4), which SVG and
// matplotlib have too. R's differ in four (gray, green, maroon, purple): R looks its
// names up itself and sends hexadecimal (core_colors()).
static const struct { const char *name; int rgb; } NAMES[] = {
  { "aliceblue", 0xF0F8FF }, { "antiquewhite", 0xFAEBD7 }, { "aqua", 0x00FFFF }, { "aquamarine", 0x7FFFD4 }, { "azure", 0xF0FFFF },
  { "beige", 0xF5F5DC }, { "bisque", 0xFFE4C4 }, { "black", 0x000000 }, { "blanchedalmond", 0xFFEBCD }, { "blue", 0x0000FF },
  { "blueviolet", 0x8A2BE2 }, { "brown", 0xA52A2A }, { "burlywood", 0xDEB887 }, { "cadetblue", 0x5F9EA0 }, { "chartreuse", 0x7FFF00 },
  { "chocolate", 0xD2691E }, { "coral", 0xFF7F50 }, { "cornflowerblue", 0x6495ED }, { "cornsilk", 0xFFF8DC }, { "crimson", 0xDC143C },
  { "cyan", 0x00FFFF }, { "darkblue", 0x00008B }, { "darkcyan", 0x008B8B }, { "darkgoldenrod", 0xB8860B }, { "darkgray", 0xA9A9A9 },
  { "darkgreen", 0x006400 }, { "darkgrey", 0xA9A9A9 }, { "darkkhaki", 0xBDB76B }, { "darkmagenta", 0x8B008B }, { "darkolivegreen", 0x556B2F },
  { "darkorange", 0xFF8C00 }, { "darkorchid", 0x9932CC }, { "darkred", 0x8B0000 }, { "darksalmon", 0xE9967A }, { "darkseagreen", 0x8FBC8F },
  { "darkslateblue", 0x483D8B }, { "darkslategray", 0x2F4F4F }, { "darkslategrey", 0x2F4F4F }, { "darkturquoise", 0x00CED1 },
  { "darkviolet", 0x9400D3 }, { "deeppink", 0xFF1493 }, { "deepskyblue", 0x00BFFF }, { "dimgray", 0x696969 }, { "dimgrey", 0x696969 },
  { "dodgerblue", 0x1E90FF }, { "firebrick", 0xB22222 }, { "floralwhite", 0xFFFAF0 }, { "forestgreen", 0x228B22 }, { "fuchsia", 0xFF00FF },
  { "gainsboro", 0xDCDCDC }, { "ghostwhite", 0xF8F8FF }, { "gold", 0xFFD700 }, { "goldenrod", 0xDAA520 }, { "gray", 0x808080 }, { "green", 0x008000 },
  { "greenyellow", 0xADFF2F }, { "grey", 0x808080 }, { "honeydew", 0xF0FFF0 }, { "hotpink", 0xFF69B4 }, { "indianred", 0xCD5C5C },
  { "indigo", 0x4B0082 }, { "ivory", 0xFFFFF0 }, { "khaki", 0xF0E68C }, { "lavender", 0xE6E6FA }, { "lavenderblush", 0xFFF0F5 },
  { "lawngreen", 0x7CFC00 }, { "lemonchiffon", 0xFFFACD }, { "lightblue", 0xADD8E6 }, { "lightcoral", 0xF08080 }, { "lightcyan", 0xE0FFFF },
  { "lightgoldenrodyellow", 0xFAFAD2 }, { "lightgray", 0xD3D3D3 }, { "lightgreen", 0x90EE90 }, { "lightgrey", 0xD3D3D3 }, { "lightpink", 0xFFB6C1 },
  { "lightsalmon", 0xFFA07A }, { "lightseagreen", 0x20B2AA }, { "lightskyblue", 0x87CEFA }, { "lightslategray", 0x778899 },
  { "lightslategrey", 0x778899 }, { "lightsteelblue", 0xB0C4DE }, { "lightyellow", 0xFFFFE0 }, { "lime", 0x00FF00 }, { "limegreen", 0x32CD32 },
  { "linen", 0xFAF0E6 }, { "magenta", 0xFF00FF }, { "maroon", 0x800000 }, { "mediumaquamarine", 0x66CDAA }, { "mediumblue", 0x0000CD },
  { "mediumorchid", 0xBA55D3 }, { "mediumpurple", 0x9370DB }, { "mediumseagreen", 0x3CB371 }, { "mediumslateblue", 0x7B68EE },
  { "mediumspringgreen", 0x00FA9A }, { "mediumturquoise", 0x48D1CC }, { "mediumvioletred", 0xC71585 }, { "midnightblue", 0x191970 },
  { "mintcream", 0xF5FFFA }, { "mistyrose", 0xFFE4E1 }, { "moccasin", 0xFFE4B5 }, { "navajowhite", 0xFFDEAD }, { "navy", 0x000080 },
  { "oldlace", 0xFDF5E6 }, { "olive", 0x808000 }, { "olivedrab", 0x6B8E23 }, { "orange", 0xFFA500 }, { "orangered", 0xFF4500 },
  { "orchid", 0xDA70D6 }, { "palegoldenrod", 0xEEE8AA }, { "palegreen", 0x98FB98 }, { "paleturquoise", 0xAFEEEE }, { "palevioletred", 0xDB7093 },
  { "papayawhip", 0xFFEFD5 }, { "peachpuff", 0xFFDAB9 }, { "peru", 0xCD853F }, { "pink", 0xFFC0CB }, { "plum", 0xDDA0DD }, { "powderblue", 0xB0E0E6 },
  { "purple", 0x800080 }, { "rebeccapurple", 0x663399 }, { "red", 0xFF0000 }, { "rosybrown", 0xBC8F8F }, { "royalblue", 0x4169E1 },
  { "saddlebrown", 0x8B4513 }, { "salmon", 0xFA8072 }, { "sandybrown", 0xF4A460 }, { "seagreen", 0x2E8B57 }, { "seashell", 0xFFF5EE },
  { "sienna", 0xA0522D }, { "silver", 0xC0C0C0 }, { "skyblue", 0x87CEEB }, { "slateblue", 0x6A5ACD }, { "slategray", 0x708090 },
  { "slategrey", 0x708090 }, { "snow", 0xFFFAFA }, { "springgreen", 0x00FF7F }, { "steelblue", 0x4682B4 }, { "tan", 0xD2B48C }, { "teal", 0x008080 },
  { "thistle", 0xD8BFD8 }, { "tomato", 0xFF6347 }, { "turquoise", 0x40E0D0 }, { "violet", 0xEE82EE }, { "wheat", 0xF5DEB3 }, { "white", 0xFFFFFF },
  { "whitesmoke", 0xF5F5F5 }, { "yellow", 0xFFFF00 }, { "yellowgreen", 0x9ACD32 }
};

static int read_color (const char *s, int c[4]) {
  c[3] = 255;
  if (s[0] != '#') {
    // (Those of R and X11 by lightness, "grey90": no other colours have such names.)
    if ((strncmp(s, "grey", 4) == 0 || strncmp(s, "gray", 4) == 0) && s[4] >= '0' && s[4] <= '9') {
      char *end;
      long  k = strtol(s + 4, &end, 10);
      if (*end || k > 100) return 0;
      c[0] = c[1] = c[2] = (int) (k * 2.55 + 0.5);
      return 1;
    }
    for (size_t k = 0; k < sizeof(NAMES) / sizeof(NAMES[0]); k++) if (strcmp(NAMES[k].name, s) == 0) {
      for (int j = 0; j < 3; j++) c[j] = NAMES[k].rgb >> (16 - 8 * j) & 255;
      return 1;
    }
    if (strcmp(s, "transparent") != 0) return 0;
    c[0] = c[1] = c[2] = 255;
    c[3] = 0;
    return 1;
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

int fig_dark (const char *color) {
  int c[4];
  if (!color || !read_color(color, c)) return 0;
  return (0.299 * c[0] + 0.587 * c[1] + 0.114 * c[2]) / 255 < 0.5;
}
