// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

/*
 * The tables and the rarer paths of fixed_math.h, where the functions, their
 * source (Arm's Optimized Routines, for fx_exp() and fx_powf()) and its
 * license are.
 *
 * Copyright (c) 1999-2022, Arm Limited (the tables and fx_exp_edge()).
 */

#include "mieco.h"
#include "fixed_math.h"


// 2^(k/128) ~= T[2k + 1] * (1 + T[2k]), as bits; T[2k + 1] less k << 45.
const uint64_t FX_EXP_TAB[256] = {
  0x0, 0x3ff0000000000000, 0x3c9b3b4f1a88bf6e, 0x3feff63da9fb3335,
  0xbc7160139cd8dc5d, 0x3fefec9a3e778061, 0xbc905e7a108766d1, 0x3fefe315e86e7f85,
  0x3c8cd2523567f613, 0x3fefd9b0d3158574, 0xbc8bce8023f98efa, 0x3fefd06b29ddf6de,
  0x3c60f74e61e6c861, 0x3fefc74518759bc8, 0x3c90a3e45b33d399, 0x3fefbe3ecac6f383,
  0x3c979aa65d837b6d, 0x3fefb5586cf9890f, 0x3c8eb51a92fdeffc, 0x3fefac922b7247f7,
  0x3c3ebe3d702f9cd1, 0x3fefa3ec32d3d1a2, 0xbc6a033489906e0b, 0x3fef9b66affed31b,
  0xbc9556522a2fbd0e, 0x3fef9301d0125b51, 0xbc5080ef8c4eea55, 0x3fef8abdc06c31cc,
  0xbc91c923b9d5f416, 0x3fef829aaea92de0, 0x3c80d3e3e95c55af, 0x3fef7a98c8a58e51,
  0xbc801b15eaa59348, 0x3fef72b83c7d517b, 0xbc8f1ff055de323d, 0x3fef6af9388c8dea,
  0x3c8b898c3f1353bf, 0x3fef635beb6fcb75, 0xbc96d99c7611eb26, 0x3fef5be084045cd4,
  0x3c9aecf73e3a2f60, 0x3fef54873168b9aa, 0xbc8fe782cb86389d, 0x3fef4d5022fcd91d,
  0x3c8a6f4144a6c38d, 0x3fef463b88628cd6, 0x3c807a05b0e4047d, 0x3fef3f49917ddc96,
  0x3c968efde3a8a894, 0x3fef387a6e756238, 0x3c875e18f274487d, 0x3fef31ce4fb2a63f,
  0x3c80472b981fe7f2, 0x3fef2b4565e27cdd, 0xbc96b87b3f71085e, 0x3fef24dfe1f56381,
  0x3c82f7e16d09ab31, 0x3fef1e9df51fdee1, 0xbc3d219b1a6fbffa, 0x3fef187fd0dad990,
  0x3c8b3782720c0ab4, 0x3fef1285a6e4030b, 0x3c6e149289cecb8f, 0x3fef0cafa93e2f56,
  0x3c834d754db0abb6, 0x3fef06fe0a31b715, 0x3c864201e2ac744c, 0x3fef0170fc4cd831,
  0x3c8fdd395dd3f84a, 0x3feefc08b26416ff, 0xbc86a3803b8e5b04, 0x3feef6c55f929ff1,
  0xbc924aedcc4b5068, 0x3feef1a7373aa9cb, 0xbc9907f81b512d8e, 0x3feeecae6d05d866,
  0xbc71d1e83e9436d2, 0x3feee7db34e59ff7, 0xbc991919b3ce1b15, 0x3feee32dc313a8e5,
  0x3c859f48a72a4c6d, 0x3feedea64c123422, 0xbc9312607a28698a, 0x3feeda4504ac801c,
  0xbc58a78f4817895b, 0x3feed60a21f72e2a, 0xbc7c2c9b67499a1b, 0x3feed1f5d950a897,
  0x3c4363ed60c2ac11, 0x3feece086061892d, 0x3c9666093b0664ef, 0x3feeca41ed1d0057,
  0x3c6ecce1daa10379, 0x3feec6a2b5c13cd0, 0x3c93ff8e3f0f1230, 0x3feec32af0d7d3de,
  0x3c7690cebb7aafb0, 0x3feebfdad5362a27, 0x3c931dbdeb54e077, 0x3feebcb299fddd0d,
  0xbc8f94340071a38e, 0x3feeb9b2769d2ca7, 0xbc87deccdc93a349, 0x3feeb6daa2cf6642,
  0xbc78dec6bd0f385f, 0x3feeb42b569d4f82, 0xbc861246ec7b5cf6, 0x3feeb1a4ca5d920f,
  0x3c93350518fdd78e, 0x3feeaf4736b527da, 0x3c7b98b72f8a9b05, 0x3feead12d497c7fd,
  0x3c9063e1e21c5409, 0x3feeab07dd485429, 0x3c34c7855019c6ea, 0x3feea9268a5946b7,
  0x3c9432e62b64c035, 0x3feea76f15ad2148, 0xbc8ce44a6199769f, 0x3feea5e1b976dc09,
  0xbc8c33c53bef4da8, 0x3feea47eb03a5585, 0xbc845378892be9ae, 0x3feea34634ccc320,
  0xbc93cedd78565858, 0x3feea23882552225, 0x3c5710aa807e1964, 0x3feea155d44ca973,
  0xbc93b3efbf5e2228, 0x3feea09e667f3bcd, 0xbc6a12ad8734b982, 0x3feea012750bdabf,
  0xbc6367efb86da9ee, 0x3fee9fb23c651a2f, 0xbc80dc3d54e08851, 0x3fee9f7df9519484,
  0xbc781f647e5a3ecf, 0x3fee9f75e8ec5f74, 0xbc86ee4ac08b7db0, 0x3fee9f9a48a58174,
  0xbc8619321e55e68a, 0x3fee9feb564267c9, 0x3c909ccb5e09d4d3, 0x3feea0694fde5d3f,
  0xbc7b32dcb94da51d, 0x3feea11473eb0187, 0x3c94ecfd5467c06b, 0x3feea1ed0130c132,
  0x3c65ebe1abd66c55, 0x3feea2f336cf4e62, 0xbc88a1c52fb3cf42, 0x3feea427543e1a12,
  0xbc9369b6f13b3734, 0x3feea589994cce13, 0xbc805e843a19ff1e, 0x3feea71a4623c7ad,
  0xbc94d450d872576e, 0x3feea8d99b4492ed, 0x3c90ad675b0e8a00, 0x3feeaac7d98a6699,
  0x3c8db72fc1f0eab4, 0x3feeace5422aa0db, 0xbc65b6609cc5e7ff, 0x3feeaf3216b5448c,
  0x3c7bf68359f35f44, 0x3feeb1ae99157736, 0xbc93091fa71e3d83, 0x3feeb45b0b91ffc6,
  0xbc5da9b88b6c1e29, 0x3feeb737b0cdc5e5, 0xbc6c23f97c90b959, 0x3feeba44cbc8520f,
  0xbc92434322f4f9aa, 0x3feebd829fde4e50, 0xbc85ca6cd7668e4b, 0x3feec0f170ca07ba,
  0x3c71affc2b91ce27, 0x3feec49182a3f090, 0x3c6dd235e10a73bb, 0x3feec86319e32323,
  0xbc87c50422622263, 0x3feecc667b5de565, 0x3c8b1c86e3e231d5, 0x3feed09bec4a2d33,
  0xbc91bbd1d3bcbb15, 0x3feed503b23e255d, 0x3c90cc319cee31d2, 0x3feed99e1330b358,
  0x3c8469846e735ab3, 0x3feede6b5579fdbf, 0xbc82dfcd978e9db4, 0x3feee36bbfd3f37a,
  0x3c8c1a7792cb3387, 0x3feee89f995ad3ad, 0xbc907b8f4ad1d9fa, 0x3feeee07298db666,
  0xbc55c3d956dcaeba, 0x3feef3a2b84f15fb, 0xbc90a40e3da6f640, 0x3feef9728de5593a,
  0xbc68d6f438ad9334, 0x3feeff76f2fb5e47, 0xbc91eee26b588a35, 0x3fef05b030a1064a,
  0x3c74ffd70a5fddcd, 0x3fef0c1e904bc1d2, 0xbc91bdfbfa9298ac, 0x3fef12c25bd71e09,
  0x3c736eae30af0cb3, 0x3fef199bdd85529c, 0x3c8ee3325c9ffd94, 0x3fef20ab5fffd07a,
  0x3c84e08fd10959ac, 0x3fef27f12e57d14b, 0x3c63cdaf384e1a67, 0x3fef2f6d9406e7b5,
  0x3c676b2c6c921968, 0x3fef3720dcef9069, 0xbc808a1883ccb5d2, 0x3fef3f0b555dc3fa,
  0xbc8fad5d3ffffa6f, 0x3fef472d4a07897c, 0xbc900dae3875a949, 0x3fef4f87080d89f2,
  0x3c74a385a63d07a7, 0x3fef5818dcfba487, 0xbc82919e2040220f, 0x3fef60e316c98398,
  0x3c8e5a50d5c192ac, 0x3fef69e603db3285, 0x3c843a59ac016b4b, 0x3fef7321f301b460,
  0xbc82d52107b43e1f, 0x3fef7c97337b9b5f, 0xbc892ab93b470dc9, 0x3fef864614f5a129,
  0x3c74b604603a88d3, 0x3fef902ee78b3ff6, 0x3c83c5ec519d7271, 0x3fef9a51fbc74c83,
  0xbc8ff7128fd391f0, 0x3fefa4afa2a490da, 0xbc8dae98e223747d, 0x3fefaf482d8e67f1,
  0x3c8ec3bc41aa2008, 0x3fefba1bee615a27, 0x3c842b94c3a9eb32, 0x3fefc52b376bba97,
  0x3c8a64a931d185ee, 0x3fefd0765b6e4540, 0xbc8e37bae43be3ed, 0x3fefdbfdad9cbe14,
  0x3c77893b4d91cd9d, 0x3fefe7c1819e90d8, 0x3c5305c14160cc89, 0x3feff3c22b8f71f1
};

// 1 / c and log2(c), for c near the center of each sixteenth of the
// range [0.7, 1.4) of a mantissa.
const double FX_LOG2F_TAB[16][2] = {
  { 0x1.661ec79f8f3bep+0, -0x1.efec65b963019p-2 },
  { 0x1.571ed4aaf883dp+0, -0x1.b0b6832d4fca4p-2 },
  { 0x1.49539f0f010bp+0, -0x1.7418b0a1fb77bp-2 },
  { 0x1.3c995b0b80385p+0, -0x1.39de91a6dcf7bp-2 },
  { 0x1.30d190c8864a5p+0, -0x1.01d9bf3f2b631p-2 },
  { 0x1.25e227b0b8eap+0, -0x1.97c1d1b3b7afp-3 },
  { 0x1.1bb4a4a1a343fp+0, -0x1.2f9e393af3c9fp-3 },
  { 0x1.12358f08ae5bap+0, -0x1.960cbbf788d5cp-4 },
  { 0x1.0953f419900a7p+0, -0x1.a6f9db6475fcep-5 },
  { 0x1p+0, 0x0p+0 },
  { 0x1.e608cfd9a47acp-1, 0x1.338ca9f24f53dp-4 },
  { 0x1.ca4b31f026aap-1, 0x1.476a9543891bap-3 },
  { 0x1.b2036576afce6p-1, 0x1.e840b4ac4e4d2p-3 },
  { 0x1.9c2d163a1aa2dp-1, 0x1.40645f0c6651cp-2 },
  { 0x1.886e6037841edp-1, 0x1.88e9c2c1b9ff8p-2 },
  { 0x1.767dcf5534862p-1, 0x1.ce0a44eb17bccp-2 }
};

// 2^(k/32), as bits, less k << 47.
const uint64_t FX_EXP2F_TAB[32] = {
  0x3ff0000000000000, 0x3fefd9b0d3158574, 0x3fefb5586cf9890f, 0x3fef9301d0125b51,
  0x3fef72b83c7d517b, 0x3fef54873168b9aa, 0x3fef387a6e756238, 0x3fef1e9df51fdee1,
  0x3fef06fe0a31b715, 0x3feef1a7373aa9cb, 0x3feedea64c123422, 0x3feece086061892d,
  0x3feebfdad5362a27, 0x3feeb42b569d4f82, 0x3feeab07dd485429, 0x3feea47eb03a5585,
  0x3feea09e667f3bcd, 0x3fee9f75e8ec5f74, 0x3feea11473eb0187, 0x3feea589994cce13,
  0x3feeace5422aa0db, 0x3feeb737b0cdc5e5, 0x3feec49182a3f090, 0x3feed503b23e255d,
  0x3feee89f995ad3ad, 0x3feeff76f2fb5e47, 0x3fef199bdd85529c, 0x3fef3720dcef9069,
  0x3fef5818dcfba487, 0x3fef7c97337b9b5f, 0x3fefa4afa2a490da, 0x3fefd0765b6e4540
};


//------------------------------------------------------
// fx_exp() for tiny, huge, infinite and NaN x.
//------------------------------------------------------
double fx_exp_edge(double x) {

  if (fabs(x) < 0x1p-54) return 1.0 + x;
  if (isnan(x))          return x;
  if (x >=  1024.0)      return INFINITY;
  if (x <= -1024.0)      return 0;

  double   tmp;
  uint64_t ki;
  uint64_t bits = fx_exp_parts(x, &tmp, &ki);

  // 512 <= |x| < 1024: the scale's exponent may have
  // overflowed into the sign bit.
  if ((ki & 0x80000000u) == 0) {
    double scale = fx_double(bits - ((uint64_t) 1009 << 52));
    return 0x1p1009 * (scale + scale * tmp);
  }

  double scale = fx_double(bits + ((uint64_t) 1022 << 52));
  double y     = scale + scale * tmp;
  if (y < 1.0) {
    // Round y to a subnormal's precision before scaling it, so that it
    // isn't rounded twice.
    double lo = scale - y + scale * tmp;
    double hi = 1.0 + y;
    lo = 1.0 - hi + y + lo;
    y  = (hi + lo) - 1.0;
  }
  return 0x1p-1022 * y;
}


//------------------------------------------------------
// The natural logarithm. With x = 2^k m, m from sqrt(1/2)
// to sqrt(2), f = m - 1 (exact) and s = f / (2 + f),
//
//   log(m) = 2 atanh(s) = f - f^2/2 + s (f^2/2 + R),
//   R = 2 s^2 / 3 + 2 s^4 / 5 + 2 s^6 / 7 + ...
//------------------------------------------------------
double fx_log(double x) {

  if (!(x > 0))    return (x == 0) ? -INFINITY : NAN;
  if (isinf(x))    return x;

  int      k = 0;
  uint64_t u = fx_bits(x);
  if ((u >> 52) == 0) { u = fx_bits(x * 0x1p54); k = -54; }  // Subnormal.
  k += (int) (u >> 52) - 1023;
  double   m = fx_double((u & 0xfffffffffffffull) | ((uint64_t) 1023 << 52));
  if (m > 0x1.6a09e667f3bcdp0) { m *= 0.5; k++; }

  double f = m - 1;
  double s = f / (2 + f);
  double z = s * s;
  double R = 0;
  for (int i = 21; i >= 3; i -= 2) R = z * (2.0 / i + R);
  double h = 0.5 * f * f;

  // ln(2), its first 32 bits and the rest: k times the first is exact.
  return k * 0x1.62e42fee00000p-1 - ((h - (s * (h + R) + k * 0x1.a39ef35793c76p-33)) - f);
}


//------------------------------------------------------
// The base-2 logarithm, correctly rounded (in all of 4 million
// arguments compared with libquadmath's): carried in pairs of
// doubles, a value and its rest. glibc's log2() gives the same
// bits for all but one argument in a thousand.
//
// With x = 2^k m, m from sqrt(1/2) to sqrt(2), and s = (m - 1)
// / (m + 1), log2(m) = (2 / ln(2)) atanh(s) = (2 / ln(2)) s (1 +
// s^2 / 3 + s^4 / 5 + ...).
//------------------------------------------------------
typedef struct { double h, l; } fx_pair_t;

// a + b, exactly.
static inline fx_pair_t fx_add2(double a, double b) {
  double s = a + b, v = s - a;
  return (fx_pair_t) { s, (a - (s - v)) + (b - v) };
}

// a b, exactly (Dekker 1971).
static inline fx_pair_t fx_mul2(double a, double b) {
  double p  = a * b;
  double t  = 134217729.0 * a, ah = t - (t - a), al = a - ah;
  double u  = 134217729.0 * b, bh = u - (u - b), bl = b - bh;
  return (fx_pair_t) { p, ((ah * bh - p) + ah * bl + al * bh) + al * bl };
}

static inline fx_pair_t fx_mul(fx_pair_t a, fx_pair_t b) {
  fx_pair_t p = fx_mul2(a.h, b.h);
  return fx_add2(p.h, p.l + (a.h * b.l + a.l * b.h));
}

static inline fx_pair_t fx_add(fx_pair_t a, fx_pair_t b) {
  fx_pair_t s = fx_add2(a.h, b.h);
  return fx_add2(s.h, s.l + (a.l + b.l));
}

double fx_log2(double x) {

  if (!(x > 0))    return (x == 0) ? -INFINITY : NAN;
  if (isinf(x))    return x;

  int      k = 0;
  uint64_t u = fx_bits(x);
  if ((u >> 52) == 0) { u = fx_bits(x * 0x1p54); k = -54; }  // Subnormal.
  k += (int) (u >> 52) - 1023;
  double   m = fx_double((u & 0xfffffffffffffull) | ((uint64_t) 1023 << 52));
  if (m > 0x1.6a09e667f3bcdp0) { m *= 0.5; k++; }
  if (m == 1) return k;

  // s = f / d, f = m - 1 (exact) and d = m + 1.
  double    f = m - 1;
  fx_pair_t d = fx_add2(m, 1);
  double    q = f / d.h;
  fx_pair_t e = fx_mul2(q, d.h);
  fx_pair_t s = fx_add2(q, (((f - e.h) - e.l) - q * d.l) / d.h);
  fx_pair_t z = fx_mul(s, s);

  double R = 0;
  for (int i = 25; i >= 7; i -= 2) R = z.h * R + 1.0 / i;

  const fx_pair_t third = { 0x1.5555555555555p-2,  0x1.5555555555555p-56 };
  const fx_pair_t fifth = { 0x1.999999999999ap-3, -0x1.999999999999ap-57 };
  const fx_pair_t scale = { 0x1.71547652b82fep+1,  0x1.777d0ffda0d24p-55 };  // 2 / ln(2)
  fx_pair_t r = fx_mul(z, fx_add(third, fx_mul(z, fx_add(fifth, fx_mul2(z.h, R)))));
  r = fx_mul(scale, fx_add(s, fx_mul(s, r)));
  fx_pair_t y = fx_add2(k, r.h);
  return y.h + (y.l + r.l);
}


//------------------------------------------------------
// The sine and cosine of 2 pi u, for u in [0, 1): of the
// angle left after taking off the nearest quarter of a
// turn (exactly), at most pi / 4, by their Taylor series.
//------------------------------------------------------
void fx_sincos_turn(double u, double *s, double *c) {

  int    q = (int) (4 * u + 0.5);
  double t = 0x1.921fb54442d18p2 * (u - 0.25 * q);
  double z = t * t;

  double a = 0, b = 0;
  for (int i = 16; i >= 2; i -= 2) {
    a = -z * (1 + a) / (i * (i + 1));  // sin(t) = t (1 + a)
    b = -z * (1 + b) / (i * (i - 1));  // cos(t) = 1 + b
  }
  double st = t + t * a, ct = 1 + b;

  switch (q & 3) {
    case 0:  *s =  st; *c =  ct; break;
    case 1:  *s =  ct; *c = -st; break;
    case 2:  *s = -st; *c = -ct; break;
    default: *s = -ct; *c =  st;
  }
}


//------------------------------------------------------
// The angle of the point (x, y), from -pi to pi. That of the
// smaller coordinate over the larger, r <= 1, by its Taylor
// series after halving it twice: tan(a / 2) = tan(a) / (1 +
// sqrt(1 + tan(a)^2)).
//------------------------------------------------------
double fx_atan2(double y, double x) {

  double a = fabs(x), b = fabs(y);
  if (a == 0 && b == 0) return 0;
  double r = (b > a) ? a / b : b / a;
  r /= 1 + sqrt(1 + r * r);
  r /= 1 + sqrt(1 + r * r);

  double z = r * r, v = 0;
  for (int i = 25; i >= 3; i -= 2) v = -z * (1.0 / i + v);
  v = 4 * (r + r * v);

  if (b > a) v = 0x1.921fb54442d18p0 - v;
  if (x < 0) v = 0x1.921fb54442d18p1 - v;
  return (y < 0) ? -v : v;
}


//======================================================
// R interface, for the tests alone: the function `which`
// (0 fx_exp(), 1 fx_log(), 2 fx_powf(), 3 fx_hypot(),
// 4 and 5 fx_sincos_turn()'s sine and cosine, 6 fx_log2(), 7 fx_atan2()) of
// each of `x` and, for 2, 3 and 7, `y`.
//======================================================
SEXP C_fixed_math(SEXP sexp_which, SEXP sexp_x, SEXP sexp_y) {

  int           which = asInteger(sexp_which);
  R_xlen_t      n     = XLENGTH(sexp_x);
  const double *x     = REAL(sexp_x);
  const double *y     = REAL(sexp_y);
  SEXP          sexp_r = PROTECT(allocVector(REALSXP, n));
  double       *r     = REAL(sexp_r);

  for (R_xlen_t i = 0; i < n; i++) {
    double s, c;
    switch (which) {
      case 0:  r[i] = fx_exp(x[i]); break;
      case 1:  r[i] = fx_log(x[i]); break;
      case 2:  r[i] = fx_powf((float) x[i], (float) y[i]); break;
      case 3:  r[i] = fx_hypot(x[i], y[i]); break;
      case 6:  r[i] = fx_log2(x[i]); break;
      case 7:  r[i] = fx_atan2(x[i], y[i]); break;
      default: fx_sincos_turn(x[i], &s, &c); r[i] = (which == 4) ? s : c;
    }
  }

  UNPROTECT(1);
  return sexp_r;
}
