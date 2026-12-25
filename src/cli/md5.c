// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The MD5 of a file, which a call record gives of its inputs. Written from
// the algorithm's description in RFC 1321 (sections 3.1 to 3.5), not from
// the program in its appendix, whose licence is RSA's. The sines of the
// table are computed: floor(2^32 |sin(i)|), whose 64 values are far enough
// from whole numbers for any sin().

#include "cli.h"

static uint32_t turn (uint32_t x, int s) { return x << s | x >> (32 - s); }

static void block (uint32_t h[4], const unsigned char *p, const uint32_t sines[64]) {

  static const int SHIFT[4][4] = { { 7, 12, 17, 22 }, { 5, 9, 14, 20 }, { 4, 11, 16, 23 }, { 6, 10, 15, 21 } };
  uint32_t x[16], a = h[0], b = h[1], c = h[2], d = h[3];
  for (int k = 0; k < 16; k++)
    x[k] = (uint32_t) p[4 * k] | (uint32_t) p[4 * k + 1] << 8 | (uint32_t) p[4 * k + 2] << 16 | (uint32_t) p[4 * k + 3] << 24;

  for (int i = 0; i < 64; i++) {
    uint32_t f;
    int      k;
    switch (i / 16) {
      case 0:  f = (b & c) | (~b & d); k = i;                break;
      case 1:  f = (b & d) | (c & ~d); k = (5 * i + 1) % 16; break;
      case 2:  f = b ^ c ^ d;          k = (3 * i + 5) % 16; break;
      default: f = c ^ (b | ~d);       k = (7 * i) % 16;
    }
    uint32_t next = b + turn(a + f + x[k] + sines[i], SHIFT[i / 16][i % 4]);
    a = d; d = c; c = b; b = next;
  }
  h[0] += a; h[1] += b; h[2] += c; h[3] += d;
}

void cli_md5 (const char *s, size_t n, char hex[33]) {

  uint32_t sines[64], h[4] = { 0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476 };
  for (int i = 0; i < 64; i++) sines[i] = (uint32_t) floor(fabs(sin(i + 1.0)) * 4294967296.0);

  size_t k = 0;
  for (; n - k >= 64; k += 64) block(h, (const unsigned char *) s + k, sines);

  // The rest, a 1 bit, zeros, and the length in bits.
  unsigned char end[128] = { 0 };
  size_t        m = n - k, len = m < 56 ? 64 : 128;
  if (m) memcpy(end, s + k, m);
  end[m] = 0x80;
  for (int j = 0; j < 8; j++) end[len - 8 + (size_t) j] = (unsigned char) ((uint64_t) n * 8 >> (8 * j));
  block(h, end, sines);
  if (len == 128) block(h, end + 64, sines);

  static const char HEX[] = "0123456789abcdef";
  for (int j = 0; j < 16; j++) {
    unsigned v = h[j / 4] >> (8 * (j % 4)) & 255;
    hex[2 * j]     = HEX[v >> 4];
    hex[2 * j + 1] = HEX[v & 15];
  }
  hex[32] = '\0';
}
