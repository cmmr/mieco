// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The k-th smallest of n values, without sorting them all: Hoare's (1961)
// quickselect, with a heapsort of what is left when the pivots have gone
// badly, so that no input takes more than O(n log n).
//
// select_kth() reorders x so that x[k] (from 0) is the value that a full
// sort would put there; x[0 .. k - 1] are no larger, and x[k + 1 .. n - 1]
// no smaller, in no particular order. x[k] has one answer, whatever the
// method; the order of the others has not, so read nothing else into them.
//
// The values are meant to be numbers. A NaN counts as larger than any
// number, Inf included, and NaNs as equal, which is where R's rPsort()
// puts them: x[k] is then NaN if fewer than k + 1 values are numbers.
//
// It allocates nothing, keeps no state and never fails, so worker threads
// can call it.

#include "mieco_core.h"
#include "select.h"

#define SEL_SMALL 16  // Sorted by insertion.


static inline void swap (double *x, int i, int j) {
  double t = x[i];
  x[i] = x[j];
  x[j] = t;
}


static void insertion_sort (double *x, int n) {
  for (int i = 1; i < n; i++) {
    double v = x[i];
    int    j = i;
    while (j > 0 && x[j - 1] > v) { x[j] = x[j - 1]; j--; }
    x[j] = v;
  }
}


// The fallback: no table of the R tests' needs it, so src/core/tests/
// test_core.c has an input made to.
// # nocov start
// Moves x[i] down the heap of n values (largest first) to its place.
static void sift_down (double *x, int i, int n) {
  double v = x[i];
  while (i < n / 2) {                       // i has a child
    int c = 2 * i + 1;
    if (c + 1 < n && x[c + 1] > x[c]) c++;
    if (!(x[c] > v)) break;
    x[i] = x[c];
    i    = c;
  }
  x[i] = v;
}

static void heap_sort (double *x, int n) {
  for (int i = n / 2 - 1; i >= 0; i--) sift_down(x, i, n);
  for (int m = n - 1; m > 0; m--) {
    swap(x, 0, m);
    sift_down(x, 0, m);
  }
}
// # nocov end


static double median3 (double a, double b, double c) {
  if (a > b) { double t = a; a = b; b = t; }
  return c <= a ? a : (c >= b ? b : c);
}


void select_kth (double *x, int n, int k) {

  // NaNs to the end.
  int m = n;
  for (int i = 0; i < m; ) {
    if (mi_isnan(x[i])) swap(x, i, --m);
    else i++;
  }
  if (k >= m) return;

  // x[k] is in x[lo .. hi], with nothing larger before lo and nothing
  // smaller after hi. Good pivots halve the range; twice as many rounds as
  // that takes are allowed.
  int lo = 0, hi = m - 1, rounds = 0;
  for (int s = m; s > 1; s /= 2) rounds += 2;

  while (hi - lo >= SEL_SMALL) {

    if (rounds-- == 0) { // # nocov start
      heap_sort(x + lo, hi - lo + 1);
      return;
    } // # nocov end

    // Values equal to the pivot stop both scans, so that ties are split
    // evenly. The pivot is one of the values: neither scan leaves the range.
    double v = median3(x[lo], x[lo + (hi - lo) / 2], x[hi]);
    int    i = lo, j = hi;
    while (i <= j) {
      while (x[i] < v) i++;
      while (x[j] > v) j--;
      if (i <= j) swap(x, i++, j--);
    }

    // Now x[lo .. j] <= v <= x[i .. hi], and what is between equals v.
    if      (k <= j) hi = j;
    else if (k >= i) lo = i;
    else return;
  }

  insertion_sort(x + lo, hi - lo + 1);
}
