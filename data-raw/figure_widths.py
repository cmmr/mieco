"""Writes src/core/figure_widths.c, the widths of one font's characters, and
src/core/figure_font.c, the same characters' outlines, which PDF and PNG files
are drawn with: tables of a TrueType file, compressed, as text.

    python3 -I data-raw/figure_widths.py Arimo-Regular.ttf Arimo-Bold.ttf

The fonts are those of Chromium OS's release of the Croscore fonts, 1.31.0
(https://storage.googleapis.com/chromeos-localmirror/distfiles/croscorefonts-1.31.0.tar.bz2,
sha256 672c3487883ec1ef83d9254240d4327b014212abc823d06d15816095867315e1), whose
name tables say "Licensed under the Apache License, Version 2.0". Later
releases of Arimo are under the SIL Open Font License: not these. Needs fonttools
(the files were written by 4.69) and zopfli (by 0.4.3).
"""

import base64
import io
import os
import struct
import sys

import zopfli.gzip
from fontTools import subset
from fontTools.ttLib import TTFont

HERE = os.path.dirname(os.path.abspath(__file__))

RANGES = [
    (0x0020, 0x007E, "ASCII"),
    (0x00A0, 0x017F, "Latin-1 and Latin Extended-A"),
    (0x0384, 0x03CE, "Greek"),
    (0x03D0, 0x03D6, "Greek: other forms of beta, theta, upsilon, phi, pi"),
    (0x03F0, 0x03F5, "Greek: other forms of kappa, rho, sigma, theta, epsilon"),
    (0x0400, 0x045F, "Cyrillic"),
    (0x2010, 0x2026, "dashes, quotes, daggers, the bullet, the ellipsis"),
    (0x2030, 0x2033, "per mille, per ten thousand, primes"),
    (0x2039, 0x203A, "single angle quotes"),
    (0x2044, 0x2044, "the fraction slash"),
    (0x2070, 0x209C, "superscripts and subscripts"),
    (0x20AC, 0x20AC, "the euro"),
    (0x2103, 0x2103, "degrees Celsius"),
    (0x2109, 0x2109, "degrees Fahrenheit"),
    (0x2113, 0x2113, "the script l of litres"),
    (0x2116, 0x2116, "numero"),
    (0x2122, 0x2122, "trade mark"),
    (0x2126, 0x2126, "ohm"),
    (0x212B, 0x212B, "angstrom"),
    (0x2153, 0x2154, "thirds"),
    (0x215B, 0x215E, "eighths"),
    (0x2190, 0x2195, "arrows"),
    (0x2202, 0x2202, "the partial differential"),
    (0x2206, 0x2206, "increment"),
    (0x220F, 0x221A, "product, sum, minus, division slash, bullet operator, square root"),
    (0x221E, 0x221E, "infinity"),
    (0x2229, 0x222B, "intersection, integral"),
    (0x2248, 0x2248, "almost equal"),
    (0x2260, 0x2265, "comparisons"),
    (0x25A0, 0x25A1, "squares"),
    (0x25B2, 0x25B2, "triangle, up"),
    (0x25BC, 0x25BC, "triangle, down"),
    (0x25CA, 0x25CF, "lozenge, circles"),
    (0x2640, 0x2642, "female, male"),
]


def read(path):
    font = TTFont(path)
    names = {str(n) for n in font["name"].names if n.nameID == 13}
    assert names == {"Licensed under the Apache License, Version 2.0"}, names
    assert font["head"].unitsPerEm == 2048
    cmap, hmtx = font.getBestCmap(), font["hmtx"]
    return lambda code: hmtx[cmap[code]][0] if code in cmap else 0


TABLES = ["glyf", "head", "hhea", "hmtx", "loca", "maxp", "cmap"]  # As figure_file.h numbers them.


def outlines(path):
    """The tables of the font with those characters alone, and without instructions for screens
    of few pixels. Letters with accents stay made of their parts, which src/core/figure_letters.c
    puts together: moved, never scaled."""
    font = TTFont(path, recalcTimestamp=False)
    options = subset.Options()
    options.hinting = options.glyph_names = False
    options.notdef_outline = True
    options.layout_features = []
    options.drop_tables += ["DSIG", "GDEF", "GPOS", "GSUB", "LTSH", "OS/2", "PCLT", "VDMX", "gasp", "hdmx", "kern", "meta"]
    s = subset.Subsetter(options)
    s.populate(unicodes=[c for lo, hi, _ in RANGES for c in range(lo, hi + 1)])
    s.subset(font)
    glyf = font["glyf"]
    for name in font.getGlyphOrder():
        for part in glyf[name].components if glyf[name].isComposite() else []:
            assert not hasattr(part, "transform") and hasattr(part, "x") and not glyf[part.glyphName].isComposite()
    file = io.BytesIO()
    font.save(file)
    font = TTFont(file)
    out = {name: font.reader[name] for name in TABLES}
    # Lengths compress better than places; and of the characters' tables, the one of the form 4.
    assert font["head"].indexToLocFormat == 0
    at = [2 * v for v in struct.unpack(f">{len(out['loca']) // 2}H", out["loca"])]
    out["loca"] = b"".join(struct.pack(">H", hi - lo) for lo, hi in zip(at, at[1:]))
    n = struct.unpack(">H", out["cmap"][2:4])[0]
    places = {struct.unpack(">L", out["cmap"][8 + 8 * k : 12 + 8 * k])[0] for k in range(n)}
    forms = [out["cmap"][k:] for k in places if out["cmap"][k : k + 2] == b"\0\4"]
    assert len(forms) == 1
    out["cmap"] = forms[0][: struct.unpack(">H", forms[0][2:4])[0]]
    return out


def font_c(fonts):
    data = b"".join(f[name] for name in TABLES for f in fonts)
    text = base64.b64encode(zopfli.gzip.compress(data, numiterations=100)).decode()
    rows = [text[k : k + 120] for k in range(0, len(text), 120)]
    return [
        "// Copyright 2010-2014 Google Inc. All Rights Reserved. (the font)",
        "// Licensed under the Apache License, Version 2.0: https://www.apache.org/licenses/LICENSE-2.0",
        "//",
        "// The font of figures in PDF and PNG files (figure_file.h): Arimo 1.31, plain and",
        "// bold, by Steve Matteson, Monotype Imaging Inc. Arimo is a trademark of Google Inc.",
        "// and may be registered in certain jurisdictions. Changed for mieco by",
        "// data-raw/figure_widths.py, which says where the font is from and wrote this file:",
        "// some of the characters, without instructions, and of the files' tables these alone.",
        "// Not edited by hand.",
        "",
        '#include "figure_file.h"',
        "",
        "// " + ", ".join(TABLES),
        "const int FIG_FONT_SIZES[FIG_N_TABLES][2] = {",
        "  " + ", ".join("{ " + ", ".join(str(len(f[name])) for f in fonts) + " }" for name in TABLES),
        "};",
        "",
        "const char FIG_FONT[][121] = {",
        *[f'  "{row}",' for row in rows],
        "};",
        "const int FIG_FONT_ROWS = sizeof FIG_FONT / sizeof FIG_FONT[0];",
        "",
    ]


def main(plain, bold):
    faces = [read(plain), read(bold)]
    out = [
        "// Copyright (c) 2010-2014 Google Inc. (the font whose widths these are)",
        "// Licensed under the Apache License, Version 2.0: https://www.apache.org/licenses/LICENSE-2.0",
        "//",
        "// The widths of the characters of Arimo 1.31, plain and bold, in units of 1/2048",
        "// of the type's size: those of Arial, Helvetica and Liberation Sans too. Written",
        "// by data-raw/figure_widths.py, which says where the font is from; not edited by",
        "// hand. Widths only: nothing of the outlines. 0: not in the font.",
        "",
        '#include "figure.h"',
        "",
    ]
    for f, name in enumerate(["PLAIN", "BOLD"]):
        out.append(f"static const unsigned short {name}[] = {{")
        for lo, hi, what in RANGES:
            values = [faces[f](c) for c in range(lo, hi + 1)]
            out.append(f"  // {what}")
            out += ["  " + ", ".join(map(str, values[k : k + 20])) + "," for k in range(0, len(values), 20)]
        out += ["  0", "};", ""]
    out.append("const fig_range_t FIG_RANGES[] = {")
    out += [f"  {{ 0x{lo:04X}, 0x{hi:04X} }}," for lo, hi, _ in RANGES]
    out += ["  { 0, 0 }", "};", "", "const unsigned short *const FIG_WIDTHS[2] = { PLAIN, BOLD };", ""]
    with open(os.path.join(HERE, "..", "src", "core", "figure_widths.c"), "w") as f:
        f.write("\n".join(out))
    with open(os.path.join(HERE, "..", "src", "core", "figure_font.c"), "w") as f:
        f.write("\n".join(font_c([outlines(plain), outlines(bold)])))


main(*sys.argv[1:])
