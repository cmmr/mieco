"""Checks the base matrix's results in tests/full/expected/rarefy.rds against
rarefy()'s algorithm written afresh: PCG32 (O'Neill 2014) on a stream made
from (seed, sample) by SplitMix64's finalizer, integers below a bound by
Lemire's method, and Knuth's selection sampling, one draw per observation.

    Rscript -e 'x <- readRDS("tests/full/expected/rarefy.rds")
      w <- function(m, f) write.table(m, f, row.names = FALSE, col.names = FALSE)
      w(x$counts, "counts.txt"); for (k in grep("^matrix_m1", names(x$results), value = TRUE)) w(x$results[[k]], paste0(k, ".txt"))'
    python data-raw/expected/rarefy.py <the folder with those files>
"""

import glob
import os
import re
import sys

MASK = (1 << 64) - 1
GOLDEN = 0x9E3779B97F4A7C15


def mix(z):
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
    return z ^ (z >> 31)


class Stream:
    def __init__(self, seed, stream):
        a = mix(((seed & MASK) + GOLDEN) & MASK)
        self.state, self.inc = 0, ((stream << 1) | 1) & MASK
        self.next()
        self.state = (self.state + mix((a + GOLDEN * (stream + 1)) & MASK)) & MASK
        self.next()

    def next(self):
        old = self.state
        self.state = (old * 6364136223846793005 + self.inc) & MASK
        x, rot = ((((old >> 18) ^ old) >> 27) & 0xFFFFFFFF), old >> 59
        return ((x >> rot) | (x << (-rot & 31))) & 0xFFFFFFFF

    def below(self, bound):
        while True:
            m = self.next() * bound
            if (m & 0xFFFFFFFF) >= ((1 << 32) - bound) % bound:
                return m >> 32


def rarefy(row, depth, seed, sample):
    total, tried, kept, out = sum(row), 0, 0, []
    if total <= depth:
        return row
    rng = Stream(seed, sample)
    for count in row:
        res = 0
        for _ in range(count):
            if kept == depth:
                break
            if rng.below(total - tried) < depth - kept:
                res += 1
                kept += 1
            tried += 1
        out.append(res)
    return out


def table(path):
    with open(path) as f:
        return [[int(float(v)) for v in line.split()] for line in f]


folder = sys.argv[1]
counts = table(os.path.join(folder, "counts.txt"))
for path in sorted(glob.glob(os.path.join(folder, "matrix_m1_d*.txt"))):
    depth, seed = map(int, re.search(r"_d(\d+)_s(\d+)", path).groups())
    want = table(path)
    got = [rarefy(row, depth, seed, s) for s, row in enumerate(counts)]
    print(os.path.basename(path), "identical" if got == want else "DIFFERENT")
