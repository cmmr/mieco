// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Gzipped files, read and written without zlib: from the formats' own
// descriptions, RFC 1951 (deflate) and RFC 1952 (gzip). Not a fast
// compressor, nor zlib's bytes, but a file that every reader of gzip takes.

#include "gzip.h"

// RFC 1951, 3.2.5: the lengths of codes 257 to 285 and the distances of
// codes 0 to 29, and how many more bits each has.
static const unsigned short LEN_BASE[29]  = { 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258 };
static const unsigned char  LEN_MORE[29]  = { 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0 };
static const unsigned short DIST_BASE[30] = { 1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577 };
static const unsigned char  DIST_MORE[30] = { 0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13 };
// 3.2.7: the order of the code lengths' own lengths.
static const unsigned char  ORDER[19]     = { 16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15 };

#define MAX_BITS 15
#define N_LIT    288
#define N_DIST   32

static void crc_table (uint32_t t[256]) {
  for (uint32_t k = 0; k < 256; k++) {
    uint32_t c = k;
    for (int j = 0; j < 8; j++) c = c & 1 ? 0xEDB88320u ^ c >> 1 : c >> 1;
    t[k] = c;
  }
}

static uint32_t crc_of (const uint32_t t[256], uint32_t crc, const char *s, size_t n) {
  crc = ~crc;
  for (size_t k = 0; k < n; k++) crc = t[(crc ^ (unsigned char) s[k]) & 255] ^ crc >> 8;
  return ~crc;
}

// The codes of the lengths `len` (3.2.2), each with its first bit lowest, as
// the stream has it. Returns 0 if there are too many codes of some length.
static int make_codes (const unsigned char *len, int n, unsigned short *code) {
  int      count[MAX_BITS + 1] = { 0 };
  unsigned next[MAX_BITS + 2], c = 0;
  for (int k = 0; k < n; k++) count[len[k]]++;
  count[0] = 0;
  for (int b = 1; b <= MAX_BITS; b++) {
    c = (c + (unsigned) count[b - 1]) << 1;
    next[b] = c;
    if (c + (unsigned) count[b] > 1u << b) return 0;
  }
  for (int k = 0; k < n; k++) {
    if (!len[k]) continue;
    unsigned v = next[len[k]]++, r = 0;
    for (int b = 0; b < len[k]; b++) r |= (v >> b & 1) << (len[k] - 1 - b);
    code[k] = (unsigned short) r;
  }
  return 1;
}


//======================================================
// Reading.
//======================================================
typedef struct {
  const unsigned char *in, *end;
  uint64_t bits;       // Those read and not yet used, the first lowest.
  int      n_bits;
  int      past;       // 1: more was wanted than there is.
  char    *out;
  size_t   n, cap;
} inflate_t;

// By the next MAX_BITS bits: a symbol and its length; 0 where no code is.
typedef unsigned short table_t[1 << MAX_BITS];

static unsigned take (inflate_t *z, int n) {
  while (z->n_bits < n) {
    if (z->in == z->end) { z->past = 1; return 0; }
    z->bits   |= (uint64_t) *z->in++ << z->n_bits;
    z->n_bits += 8;
  }
  unsigned v = (unsigned) (z->bits & ((UINT64_C(1) << n) - 1));
  z->bits   >>= n;
  z->n_bits  -= n;
  return v;
}

static int make_table (const unsigned char *len, int n, table_t t) {
  unsigned short code[N_LIT];
  if (!make_codes(len, n, code)) return 0;
  memset(t, 0, sizeof(table_t));
  for (int k = 0; k < n; k++)
    if (len[k]) for (unsigned v = code[k]; v < 1u << MAX_BITS; v += 1u << len[k]) t[v] = (unsigned short) (k << 4 | len[k]);
  return 1;
}

// The next symbol, or -1.
static int symbol (inflate_t *z, const table_t t) {
  while (z->n_bits < MAX_BITS && z->in < z->end) {
    z->bits   |= (uint64_t) *z->in++ << z->n_bits;
    z->n_bits += 8;
  }
  unsigned v = t[z->bits & ((1u << MAX_BITS) - 1)];
  int      n = (int) (v & 15);
  if (!n || n > z->n_bits) return -1;
  z->bits  >>= n;
  z->n_bits -= n;
  return (int) (v >> 4);
}

static void room (inflate_t *z, size_t more) {
  if (z->cap - z->n > more) return;
  size_t cap = z->cap;
  while (cap - z->n <= more) {
    if (cap > SIZE_MAX / 2) mi_no_memory("cannot allocate %g bytes", 2 * (double) cap); // # nocov
    cap *= 2;
  }
  char *out = (char *) mi_alloc(cap, 1);
  memcpy(out, z->out, z->n);
  z->out = out;
  z->cap = cap;
}

// One block (3.2.3); *last gets its first bit. Returns 0 if it is damaged.
static int inflate_block (inflate_t *z, table_t lit, table_t dist, int *last) {

  *last = (int) take(z, 1);
  unsigned type = take(z, 2);
  if (z->past || type == 3) return 0;

  if (type == 0) {
    take(z, z->n_bits % 8);
    unsigned n = take(z, 16), not_n = take(z, 16);
    if (z->past || (n ^ not_n) != 0xFFFF) return 0;
    room(z, n);
    for (; n; n--) z->out[z->n++] = (char) take(z, 8);
    return !z->past;
  }

  unsigned char len[N_LIT + N_DIST] = { 0 };
  if (type == 1) {
    for (int k = 0; k < N_LIT; k++) len[k] = k < 144 ? 8 : k < 256 ? 9 : k < 280 ? 7 : 8;
    make_table(len, N_LIT, lit);
    memset(len, 5, 30);
    make_table(len, 30, dist);
  }
  else {
    int n_lit = (int) take(z, 5) + 257, n_dist = (int) take(z, 5) + 1, n_len = (int) take(z, 4) + 4;
    if (n_lit > 286 || n_dist > 30) return 0;
    for (int k = 0; k < n_len; k++) len[ORDER[k]] = (unsigned char) take(z, 3);
    if (z->past || !make_table(len, 19, lit)) return 0;
    memset(len, 0, sizeof len);
    for (int k = 0; k < n_lit + n_dist; ) {
      int s = symbol(z, lit);
      if (s < 0) return 0;
      if (s < 16) { len[k++] = (unsigned char) s; continue; }
      if (s == 16 && !k) return 0;
      unsigned char v    = s == 16 ? len[k - 1] : 0;
      int           many = s == 16 ? 3 + (int) take(z, 2) : s == 17 ? 3 + (int) take(z, 3) : 11 + (int) take(z, 7);
      if (z->past || k + many > n_lit + n_dist) return 0;
      while (many--) len[k++] = v;
    }
    if (!len[256] || !make_table(len, n_lit, lit) || !make_table(len + n_lit, n_dist, dist)) return 0;
  }

  for (;;) {
    int s = symbol(z, lit);
    if (s < 0 || s > 285) return 0;
    if (s == 256) return 1;
    room(z, 258);
    if (s < 256) { z->out[z->n++] = (char) s; continue; }
    size_t n = LEN_BASE[s - 257] + take(z, LEN_MORE[s - 257]);
    int    d = symbol(z, dist);
    if (d < 0 || d > 29) return 0;
    size_t back = DIST_BASE[d] + take(z, DIST_MORE[d]);
    if (z->past || back > z->n) return 0;
    for (; n; n--, z->n++) z->out[z->n] = z->out[z->n - back];
  }
}

static uint32_t word_at (const unsigned char *p) {
  return (uint32_t) p[0] | (uint32_t) p[1] << 8 | (uint32_t) p[2] << 16 | (uint32_t) p[3] << 24;
}

// The header of a member (RFC 1952, 2.3): what follows it, or NULL.
static const unsigned char *skip_header (const unsigned char *p, const unsigned char *end) {
  if (end - p < 18 || p[0] != 0x1f || p[1] != 0x8b || p[2] != 8 || p[3] & 0xE0) return NULL;
  int flags = p[3];
  p += 10;
  if (flags & 4) {                                   // FEXTRA
    size_t n = (size_t) p[0] | (size_t) p[1] << 8;
    if ((size_t) (end - p) < n + 2) return NULL;
    p += n + 2;
  }
  for (int f = 8; f <= 16; f *= 2) {                 // FNAME, FCOMMENT
    if (!(flags & f)) continue;
    p = (const unsigned char *) memchr(p, 0, (size_t) (end - p));
    if (!p) return NULL;
    p++;
  }
  if (flags & 2) { if (end - p < 2) return NULL; p += 2; }   // FHCRC
  return p;
}

char *mi_gunzip (const char *in, size_t n, size_t *n_out) {

  const unsigned char *p = (const unsigned char *) in, *end = p + n;
  uint32_t             t[256];
  crc_table(t);
  // A file is rarely more than ten times its gzipped self, and says itself how
  // long it is, but for multiples of 4 GB.
  size_t     guess = n >= 4 ? word_at(end - 4) : 0;
  inflate_t  z     = { NULL, end, 0, 0, 0, NULL, 0, (guess / 10 < n ? guess : 10 * n) + 512 };
  table_t   *codes = (table_t *) mi_alloc(2, sizeof(table_t));
  z.out = (char *) mi_alloc(z.cap, 1);

  // Members, one after another; what is no member ends them, as gzip has it.
  for (int first = 1; ; first = 0) {
    const unsigned char *body = skip_header(p, end);
    if (!body) {
      // (The start of a member that is cut short is no such end.)
      if (first || (end - p >= 2 && p[0] == 0x1f && p[1] == 0x8b)) return NULL;
      break;
    }
    size_t from = z.n;
    int    last = 0;
    z.in   = body;
    z.bits = 0;
    z.n_bits = 0;
    while (!last) if (!inflate_block(&z, codes[0], codes[1], &last)) return NULL;
    p = z.in - z.n_bits / 8;
    if (end - p < 8 || word_at(p) != crc_of(t, 0, z.out + from, z.n - from) || word_at(p + 4) != (uint32_t) (z.n - from)) return NULL;
    p += 8;
  }
  z.out[z.n] = '\0';
  *n_out = z.n;
  return z.out;
}


//======================================================
// Writing. The text is cut into blocks, each with its own
// codes and with no look at the one before.
//======================================================
#define BLOCK   (1 << 17)
#define WINDOW  (1 << 15)
#define HASH    (1 << 15)
#define TRIES   32

struct mi_gz {
  mi_out_t  to;
  uint32_t  table[256], crc;
  uint64_t  total, bits;
  int       n_bits;
  size_t    n;                 // Bytes in `block`.
  size_t    n_buf;
  char      block[BLOCK];
  char      buf[4096];
  int       head[HASH], prev[BLOCK];
  uint32_t  token[BLOCK];      // A byte, or a length << 16 and a distance.
};

static void put_byte (mi_gz_t *z, unsigned b) {
  z->buf[z->n_buf++] = (char) b;
  if (z->n_buf == sizeof(z->buf)) { z->to.put(z->to.ctx, z->buf, z->n_buf); z->n_buf = 0; }
}

static void put_bits (mi_gz_t *z, unsigned v, int n) {
  z->bits   |= (uint64_t) v << z->n_bits;
  z->n_bits += n;
  while (z->n_bits >= 8) { put_byte(z, (unsigned) (z->bits & 255)); z->bits >>= 8; z->n_bits -= 8; }
}

// The lengths, of at most `limit` bits, of Huffman's codes for the counts
// `freq`. Where a code is too long, counts are made more alike and the tree is
// built again.
static void code_lengths (const unsigned *freq, int n, int limit, unsigned char *len) {

  unsigned f[2 * N_LIT];
  int      up[2 * N_LIT], alive[2 * N_LIT], used = 0;
  memset(len, 0, (size_t) n);
  for (int k = 0; k < n; k++) { f[k] = freq[k]; used += freq[k] > 0; }
  // (A code needs two symbols, so that it is a whole one.)
  for (int k = 0; used < 2; k++) if (!f[k]) { f[k] = 1; used++; }

  for (;;) {
    int m = n, left = 0;
    for (int k = 0; k < n; k++) if (f[k]) alive[left++] = k;
    while (left > 1) {
      int a = 0, b = 1;    // The places of the two smallest.
      if (f[alive[b]] < f[alive[a]]) { a = 1; b = 0; }
      for (int k = 2; k < left; k++) {
        if      (f[alive[k]] < f[alive[a]]) { b = a; a = k; }
        else if (f[alive[k]] < f[alive[b]]) b = k;
      }
      f[m] = f[alive[a]] + f[alive[b]];
      up[alive[a]] = up[alive[b]] = m;
      alive[a < b ? a : b] = m++;
      alive[a < b ? b : a] = alive[--left];
    }
    int depth[2 * N_LIT], most = 0;
    depth[m - 1] = 0;
    for (int k = m - 2; k >= 0; k--) {
      if (k < n && !f[k]) continue;
      depth[k] = depth[up[k]] + 1;
      if (k < n) { len[k] = (unsigned char) depth[k]; if (depth[k] > most) most = depth[k]; }
    }
    if (most <= limit) return;
    for (int k = 0; k < n; k++) if (f[k]) f[k] = f[k] / 2 + 1;
  }
}

static int code_of (const unsigned short *base, int n, unsigned x) {
  int k = n - 1;
  while (base[k] > x) k--;
  return k;
}

static void put_block (mi_gz_t *z, int last) {

  unsigned lit[N_LIT] = { 0 }, dist[N_DIST] = { 0 };
  int      n = (int) z->n, n_tok = 0;
  for (int k = 0; k < HASH; k++) z->head[k] = -1;

#define HASH_AT(i) (((unsigned) (unsigned char) z->block[i] << 10 ^ (unsigned) (unsigned char) z->block[(i) + 1] << 5 ^ (unsigned char) z->block[(i) + 2]) & (HASH - 1))

  // What came before, at most WINDOW back, is written as where it is.
  for (int i = 0; i < n; ) {
    int best = 2, from = 0;
    if (i + 2 < n) {
      int most = n - i < 258 ? n - i : 258, tries = TRIES;
      for (int j = z->head[HASH_AT(i)]; j >= 0 && i - j <= WINDOW && tries && best < most; j = z->prev[j], tries--) {
        if (z->block[j + best] != z->block[i + best]) continue;
        int m = 0;
        while (m < most && z->block[j + m] == z->block[i + m]) m++;
        if (m > best) { best = m; from = i - j; }
      }
    }
    int step = best > 2 ? best : 1;
    if (best > 2) {
      z->token[n_tok++] = (uint32_t) best << 16 | (uint32_t) from;
      lit[257 + code_of(LEN_BASE, 29, (unsigned) best)]++;
      dist[code_of(DIST_BASE, 30, (unsigned) from)]++;
    }
    else {
      z->token[n_tok++] = (unsigned char) z->block[i];
      lit[(unsigned char) z->block[i]]++;
    }
    for (int k = i; k < i + step && k + 2 < n; k++) { unsigned h = HASH_AT(k); z->prev[k] = z->head[h]; z->head[h] = k; }
    i += step;
  }
  lit[256] = 1;

  unsigned char  len[N_LIT + N_DIST] = { 0 }, own[19];
  unsigned short l_code[N_LIT] = { 0 }, d_code[N_DIST] = { 0 }, o_code[19] = { 0 };
  unsigned       o_freq[19] = { 0 };
  unsigned char *d_len = len + 286;
  code_lengths(lit, 286, MAX_BITS, len);
  code_lengths(dist, 30, MAX_BITS, d_len);
  make_codes(len, 286, l_code);
  make_codes(d_len, 30, d_code);

  // The codes' lengths, all 316, with a code of their own for each. (No runs.)
  for (int k = 0; k < 316; k++) o_freq[len[k]]++;
  code_lengths(o_freq, 19, 7, own);
  make_codes(own, 19, o_code);
  put_bits(z, (unsigned) last, 1);
  put_bits(z, 2, 2);
  put_bits(z, 286 - 257, 5);
  put_bits(z, 30 - 1, 5);
  put_bits(z, 19 - 4, 4);
  for (int k = 0; k < 19; k++)  put_bits(z, own[ORDER[k]], 3);
  for (int k = 0; k < 316; k++) put_bits(z, o_code[len[k]], own[len[k]]);

  for (int k = 0; k < n_tok; k++) {
    unsigned t = z->token[k];
    if (t < 65536) { put_bits(z, l_code[t], len[t]); continue; }
    unsigned m = t >> 16, d = t & 65535;
    int      a = code_of(LEN_BASE, 29, m), b = code_of(DIST_BASE, 30, d);
    put_bits(z, l_code[257 + a], len[257 + a]);
    put_bits(z, m - LEN_BASE[a], LEN_MORE[a]);
    put_bits(z, d_code[b], d_len[b]);
    put_bits(z, d - DIST_BASE[b], DIST_MORE[b]);
  }
  put_bits(z, l_code[256], len[256]);
  z->n = 0;
}

mi_gz_t *mi_gz_new (const mi_out_t *to) {
  mi_gz_t *z = (mi_gz_t *) mi_alloc(1, sizeof(mi_gz_t));
  memset(z, 0, sizeof(*z));
  z->to = *to;
  crc_table(z->table);
  static const unsigned char HEAD[10] = { 0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 255 };
  for (int k = 0; k < 10; k++) put_byte(z, HEAD[k]);
  return z;
}

void mi_gz_put (mi_gz_t *z, const char *s, size_t n) {
  z->crc    = crc_of(z->table, z->crc, s, n);
  z->total += n;
  while (n) {
    size_t m = BLOCK - z->n < n ? BLOCK - z->n : n;
    memcpy(z->block + z->n, s, m);
    z->n += m;
    s    += m;
    n    -= m;
    if (z->n == BLOCK) put_block(z, 0);
  }
}

void mi_gz_end (mi_gz_t *z) {
  put_block(z, 1);
  if (z->n_bits) put_bits(z, 0, 8 - z->n_bits);
  for (int k = 0; k < 4; k++) put_byte(z, z->crc >> (8 * k) & 255);
  for (int k = 0; k < 4; k++) put_byte(z, (unsigned) (z->total >> (8 * k)) & 255);
  if (z->n_buf) z->to.put(z->to.ctx, z->buf, z->n_buf);
  z->n_buf = 0;
}
