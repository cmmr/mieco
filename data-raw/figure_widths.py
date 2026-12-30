"""Writes src/core/figure_widths.c, the widths of one font's characters, and
src/cli/fonts/, the same characters' outlines, which the command-line program
draws in PDF and PNG files. (The outlines are in the program alone, not in the
core or the R package.)

    python3 -I data-raw/figure_widths.py Arimo-Regular.ttf Arimo-Bold.ttf

The fonts are those of Chromium OS's release of the Croscore fonts, 1.31.0
(https://storage.googleapis.com/chromeos-localmirror/distfiles/croscorefonts-1.31.0.tar.bz2,
sha256 672c3487883ec1ef83d9254240d4327b014212abc823d06d15816095867315e1), whose
name tables say "Licensed under the Apache License, Version 2.0". Later
releases of Arimo are under the SIL Open Font License: not these. Needs fonttools
(the files were written by 4.69).
"""

import os
import sys

from fontTools import subset
from fontTools.ttLib import TTFont

HERE = os.path.dirname(os.path.abspath(__file__))

RANGES = [
    (0x0020, 0x007E, "ASCII"),
    (0x00A0, 0x017F, "Latin-1 and Latin Extended-A"),
    (0x0384, 0x03CE, "Greek"),
    (0x0400, 0x045F, "Cyrillic"),
    (0x2010, 0x2026, "dashes, quotes, the ellipsis"),
    (0x2070, 0x208E, "superscripts and subscripts"),
    (0x2190, 0x2195, "arrows"),
    (0x2212, 0x2212, "the minus sign"),
    (0x2248, 0x2248, "almost equal"),
    (0x2260, 0x2265, "comparisons"),
]


def read(path):
    font = TTFont(path)
    names = {str(n) for n in font["name"].names if n.nameID == 13}
    assert names == {"Licensed under the Apache License, Version 2.0"}, names
    assert font["head"].unitsPerEm == 2048
    cmap, hmtx = font.getBestCmap(), font["hmtx"]
    return lambda code: hmtx[cmap[code]][0] if code in cmap else 0


def outlines(path, to):
    """The font with those characters alone, and without instructions for screens of few
    pixels. Letters with accents stay made of their parts, which src/cli/letters.c puts
    together: moved, never scaled."""
    font = TTFont(path, recalcTimestamp=False)
    options = subset.Options()
    options.hinting = options.glyph_names = False
    options.notdef_outline = True
    options.layout_features = []
    options.name_IDs = [0, 1, 2, 3, 4, 5, 6, 7, 13, 14]
    options.drop_tables += ["DSIG", "GDEF", "GPOS", "GSUB", "LTSH", "OS/2", "PCLT", "VDMX", "gasp", "hdmx", "kern", "meta"]
    s = subset.Subsetter(options)
    s.populate(unicodes=[c for lo, hi, _ in RANGES for c in range(lo, hi + 1)])
    s.subset(font)
    font["name"].setName("Changed for mieco (data-raw/figure_widths.py): some of the characters, without instructions.", 10, 3, 1, 0x409)
    glyf = font["glyf"]
    for name in font.getGlyphOrder():
        for part in glyf[name].components if glyf[name].isComposite() else []:
            assert not hasattr(part, "transform") and hasattr(part, "x") and not glyf[part.glyphName].isComposite()
    font.save(to)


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
    fonts = os.path.join(HERE, "..", "src", "cli", "fonts")
    os.makedirs(fonts, exist_ok=True)
    outlines(plain, os.path.join(fonts, "arimo.ttf"))
    outlines(bold, os.path.join(fonts, "arimo_bold.ttf"))


main(*sys.argv[1:])
