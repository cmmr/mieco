// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// core_math.h's fused multiply-add against the processor's, on random arguments of every
// size: gcc -O2 -mfma -ffp-contract=off -I<port> fma_test.c <port>/cm_fma.c -lm && ./a.out

#include <stdio.h>
#include "core_math.h"

static uint64_t s = 88172645463325252ull;
static uint64_t next (void) { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s * 0x2545F4914F6CDD1Dull; }
static double number (int kind) {
  uint64_t u = next(), e;
  double x;
  if      (kind == 0) e = u >> 53;                                // Any exponent.
  else if (kind == 1) e = 1023 - 30 + (u >> 40) % 60;             // Near 1.
  else                e = 1023 - 3 + (u >> 40) % 6;
  uint64_t m = next() & 0xfffffffffffffull;
  if (next() % 4 == 0) m &= ~0ull << (next() % 52);               // Few bits: ties and exact sums.
  u = (next() & (1ull << 63)) | (e % 2048) << 52 | (m & 0xfffffffffffffull);
  memcpy(&x, &u, 8);
  return x;
}

int main (void) {
  long bad = 0, slow = 0, n = 200000000;
  for (long i = 0; i < n; i++) {
    int    kind = i % 4;
    double x = number(kind % 3), y = number(kind % 3), z = number(kind % 3), a, b, c;
    if (kind == 3) z = -(x * y) * (1 + (double) (next() % 3) * 0x1p-52);   // What cancels.
    a = __builtin_fma(x, y, z); b = cm_fma_soft(x, y, z); c = cm_fma_slow(x, y, z);
    if (cm_bits(a) != cm_bits(b) && !(a != a && b != b)) { if (bad++ < 5) printf("%a %a %a: %a, not %a\n", x, y, z, b, a); }
    if (cm_bits(a) != cm_bits(c) && !(a != a && c != c)) { if (slow++ < 5) printf("slow: %a %a %a: %a, not %a\n", x, y, z, c, a); }
  }
  printf("%ld triples: cm_fma_soft() differs in %ld, cm_fma_slow() in %ld\n", n, bad, slow);
  return bad || slow;
}
