# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""What src/core calls of the C library that computes, rounds, sorts, reads or writes numbers.

    python data-raw/core_math/inventory.py

prints, for each function, the places it is called from (a count of the text, without comments and
strings), in how many files, and the files with the most. plans/core_math.md.
"""

import collections
import re
from pathlib import Path

CORE = Path(__file__).resolve().parents[2] / "src" / "core"
LIBRARY = """exp exp2 expm1 log log2 log10 log1p pow sin cos tan asin acos atan atan2 sinh cosh tanh asinh acosh atanh cbrt hypot lgamma tgamma
 erf erfc powf expf logf | sqrt sqrtf fma fabs floor ceil trunc round rint nearbyint fmod remainder remquo ldexp frexp nextafter copysign fmin fmax
 | strtod atof snprintf mi_vsnprintf qsort""".split("|")
FIXED = "fx_exp fx_log fx_qlog fx_log2 fx_powf fx_hypot fx_sincos_turn fx_atan2".split()

calls = collections.defaultdict(collections.Counter)
for f in sorted(CORE.rglob("*.[ch]")):
    if "tests" in f.parts or f.name == "schema_data.c":
        continue
    text = f.read_text(encoding="utf-8")
    text = re.sub(r"/\*.*?\*/", " ", text, flags=re.S)
    text = re.sub(r'"(\\.|[^"\\\n])*"', '""', text)
    text = re.sub(r"//[^\n]*", "", text)
    for name in re.findall(r"(?<![\w.>])([a-z]\w*)\s*\(", text):
        calls[name][str(f.relative_to(CORE))] += 1
for title, names in zip(("Not exactly specified", "Exact, or rounded once by IEEE 754", "Text and sorting", "fixed_math.h"), [*map(str.split, LIBRARY), FIXED]):
    print(f"\n{title}")
    for n in names:
        if calls[n]:
            print(f"  {n:15}{sum(calls[n].values()):5} in {len(calls[n]):3} files: " + ", ".join(f"{k} {v}" for k, v in calls[n].most_common(6)))
    print(f"  {'':15}{sum(sum(calls[n].values()) for n in names):5} by {sum(1 for n in names if calls[n])} functions")
