# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""What the builds of eval.c gave, against MPFR's values and against each other.

    python check.py <dir of inputs.py> <set>,<set>,... <build> [<build> ...]

The builds' values are <dir>/out/<build>.<set>.<fn>.bin; the first build is held to the
reference, and the others to the first. The largest error in units of the last place, how many values are not
the nearest double, of how many whose neighbour is not a tie, and in how many each other build differs.
"""

import sys
from pathlib import Path

import numpy as np

at, sets, builds = Path(sys.argv[1]), sys.argv[2].split(","), sys.argv[3:]
N = 400000   # (The random arguments come first; the hard cases say nothing of how often.)
order = "exp expm1 exp2 log qlog log1p log2 log10 pow powf sin cos sin_turn cos_turn tan asin acos atan atan2 sinh cosh tanh asinh acosh atanh cbrt hypot lgamma tgamma erf erfc".split()
print(f"{'':14}{'values':>8}{'worst':>10}{'not nearest':>12}{'per 1000 random':>16}  other bits than {builds[0]}: " + " ".join(builds[1:]))
for s in sets:
    for fn in order:
        f = at / "out" / f"{builds[0]}.{s}.{fn}.bin"
        if not f.exists():
            continue
        y = np.fromfile(f)
        near, rest = np.fromfile(at / "ref" / f"{fn}.bin").reshape(-1, 2).T
        single = fn == "powf"
        ok = np.isfinite(near) & np.isfinite(y)
        ulp = np.spacing(np.abs(near[ok]).astype("f4")).astype(float) if single else np.spacing(np.abs(near[ok]))
        err = np.abs((y[ok] - near[ok]) / ulp - rest[ok])
        odd = ~((np.isnan(near) & np.isnan(y)) | (near == y))
        gone = odd & ~ok
        same = []
        for b in builds[1:]:
            g = at / "out" / f"{b}.{s}.{fn}.bin"
            z = np.fromfile(g) if g.exists() else None
            same.append("-" if z is None or len(z) != len(y) else str(int((z.view("u8") != y.view("u8")).sum())))
        n = int(odd.sum())
        print(f"{s + ' ' + fn:14}{len(y):8}{err.max():10.3f}{n:12}{1000 * odd[:N].mean():16.3f}  {' '.join(f'{v:>8}' for v in same)}" + (f"   ({int(gone.sum())} infinite or NaN where it should not be, or not where it should)" if gone.any() else ""))
