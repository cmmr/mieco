// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

/*
 * Exact k nearest neighbours of every point, straight from the
 * packed lower triangle of a dist object, for umap() and
 * tsne().
 *
 * Neighbours are ordered by distance, ties going to the lower
 * index, as R's order() does in uwot's dist_nn() and as bhtsne
 * does. Two distances within MI_TIE of themselves are a tie:
 * the same number, but for the rounding on the way to it, which
 * is no reason to prefer one neighbour to another
 * (plans/perturbation.md, "Tied neighbours"). Each distance is
 * reported as it is.
 *
 * Which k they are is asked twice only where it is open. A heap
 * finds the k smallest numbers, and the smallest one that was
 * left out. If that is no tie with the k-th, those are the
 * neighbours. Else the neighbours are all that are nearer than
 * the tie, and of the tie those that come first.
 *
 * Each task finds the neighbours of KNN_ROWS points.
 * Distances to earlier points come from other columns of the
 * packed triangle; they are read as contiguous runs, one per
 * column, for all of the task's points at once, which is far
 * faster than gathering each point's row with a stride.
 *
 * Determinism: each point's neighbours are found by one
 * thread, offering candidates in a fixed order.
 */

#include "mieco_core.h"

// Points per parallel task.
#define KNN_ROWS 64


static int           kn_n;     // Points.
static int           kn_k;     // Neighbours per point.
static int           kn_self;  // Count each point among its own?
static int           kn_plain; // Only the numbers count: leave ties as they are.
static const double *kn_d;     // Packed lower triangle.
static int          *kn_idx;   // n x k, row-major, 0-based.
static double       *kn_dist;  // n x k, row-major.


// Is (d1, j1) closer than (d2, j2)?
static inline int nbr_less(double d1, int j1, double d2, int j2) {
  return d1 < d2 || (d1 == d2 && j1 < j2);
}


// Is `far` >= `near` the same distance but for rounding?
static inline int is_tied(double near, double far) {
  return far <= near * (1 + MI_TIE);
}


// Offer (d, j) to a max-heap of the k closest so far. *out is
// the smallest distance refused, or put out again, that could
// be a tie with the k-th.
static inline void heap_offer(double *hd, int *hj, int *size, int k, double d, int j, double *out) {

  int i;

  if (*size < k) {
    i = (*size)++;
    while (i > 0) {
      int p = (i - 1) / 2;
      if (!nbr_less(hd[p], hj[p], d, j)) break;
      hd[i] = hd[p]; hj[i] = hj[p];
      i = p;
    }
    hd[i] = d; hj[i] = j;
    return;
  }

  if (!is_tied(hd[0], d)) return;
  if (!nbr_less(d, j, hd[0], hj[0])) { if (d < *out) *out = d; return; }
  if (hd[0] < *out) *out = hd[0];

  // Replace the root and sift down.
  i = 0;
  for (;;) {
    int c = 2 * i + 1;
    if (c >= k) break;
    if (c + 1 < k && nbr_less(hd[c], hj[c], hd[c + 1], hj[c + 1])) c++;
    if (!nbr_less(d, j, hd[c], hj[c])) break;
    hd[i] = hd[c]; hj[i] = hj[c];
    i = c;
  }
  hd[i] = d; hj[i] = j;
}


// Sort a full max-heap into ascending order, in place.
static void heap_sort(double *hd, int *hj, int k) {

  for (int end = k - 1; end > 0; end--) {

    double d = hd[end]; int j = hj[end];
    hd[end] = hd[0];    hj[end] = hj[0];

    int i = 0;
    for (;;) {
      int c = 2 * i + 1;
      if (c >= end) break;
      if (c + 1 < end && nbr_less(hd[c], hj[c], hd[c + 1], hj[c + 1])) c++;
      if (!nbr_less(d, j, hd[c], hj[c])) break;
      hd[i] = hd[c]; hj[i] = hj[c];
      i = c;
    }
    hd[i] = d; hj[i] = j;
  }
}


// Sort m pairs by index, in place: a heap again.
static void index_sort(double *hd, int *hj, int m) {
  for (int start = m / 2 - 1, end = m; end > 1; ) {
    int i;
    if (start >= 0) i = start--;          // Making the heap ...
    else {                                // ... and taking it down.
      double d = hd[--end]; int j = hj[end];
      hd[end] = hd[0]; hj[end] = hj[0];
      hd[0] = d;       hj[0] = j;
      i = 0;
    }
    double d = hd[i]; int j = hj[i];
    for (;;) {
      int c = 2 * i + 1;
      if (c >= end) break;
      if (c + 1 < end && hj[c + 1] > hj[c]) c++;
      if (hj[c] < j) break;
      hd[i] = hd[c]; hj[i] = hj[c];
      i = c;
    }
    hd[i] = d; hj[i] = j;
  }
}


// Neighbours in ascending order of distance: those of a tie
// in order of index.
static void order_ties(double *hd, int *hj, int k) {
  for (int s = 0, e; s < k; s = e) {
    int sorted = 1;
    for (e = s + 1; e < k && is_tied(hd[s], hd[e]); e++) sorted &= hj[e] > hj[e - 1];
    if (!sorted) index_sort(hd + s, hj + s, e - s);
  }
}


//------------------------------------------------------
// The rows i0 to i1 - 1 that have a tie at their k-th
// neighbour (`tie[i - i0]`, that neighbour's distance; or
// -1): of the heap, keep what is nearer than the tie, and
// fill up with the tie's, in order of index.
//------------------------------------------------------
static void settle_ties(int i0, int i1, const double *tie) {

  int n = kn_n, k = kn_k, open = 0;
  int size[KNN_ROWS];

  for (int i = i0; i < i1; i++) {
    int r = i - i0;
    size[r] = k;
    if (tie[r] < 0) continue;
    double *hd = kn_dist + (size_t) i * k;
    int    *hj = kn_idx  + (size_t) i * k, m = 0;
    for (int t = 0; t < k; t++)
      if (!is_tied(hd[t], tie[r])) { hd[m] = hd[t]; hj[m++] = hj[t]; }
    size[r] = m;
    open++;
  }

  #define ADD(i, x, j) {                                                     \
    int    r_ = (i) - i0;                                                    \
    double x_ = (x);                                                         \
    if (size[r_] < k && is_tied(x_, tie[r_]) && is_tied(tie[r_], x_)) {      \
      kn_dist[(size_t) (i) * k + size[r_]] = x_;                             \
      kn_idx [(size_t) (i) * k + size[r_]] = (j);                            \
      if (++size[r_] == k) open--;                                           \
    }                                                                        \
  }

  // Every row reads its distances in order of index.
  for (int j = 0; j < i0 && open; j++) {
    const double *d = kn_d + dist_col_start(j, n) + (i0 - j - 1);
    for (int i = i0; i < i1; i++) ADD(i, d[i - i0], j)
  }
  for (int i = i0; i < i1; i++) {
    for (int j = i0; j < i && size[i - i0] < k; j++) ADD(i, kn_d[dist_col_start(j, n) + (i - j - 1)], j)
    if (kn_self) ADD(i, 0.0, i)
    const double *d = kn_d + dist_col_start(i, n);
    for (int j = i + 1; j < n && size[i - i0] < k; j++) ADD(i, d[j - i - 1], j)
  }

  #undef ADD

  // Heaps again, in place.
  for (int i = i0; i < i1; i++) {
    if (tie[i - i0] < 0) continue;
    double *hd = kn_dist + (size_t) i * k, none = INFINITY;
    int    *hj = kn_idx  + (size_t) i * k, m = 0;
    for (int t = 0; t < k; t++) heap_offer(hd, hj, &m, k, hd[t], hj[t], &none);
  }
}


static void *knn_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n         = kn_n;
  int k         = kn_k;
  int n_tasks   = (n + KNN_ROWS - 1) / KNN_ROWS;

  int    sizes[KNN_ROWS];
  double out[KNN_ROWS];

  for (int task = thread_i; task < n_tasks; task += n_threads) {

    int i0 = task * KNN_ROWS;
    int i1 = (i0 + KNN_ROWS < n) ? i0 + KNN_ROWS : n;
    int nr = i1 - i0;

    // Heaps live in the output rows.
    for (int r = 0; r < nr; r++) { sizes[r] = 0; out[r] = INFINITY; }

    #define HEAP(i) kn_dist + (size_t) (i) * k, kn_idx + (size_t) (i) * k, sizes + ((i) - i0), k
    #define OUT(i)  out + ((i) - i0)

    // Columns left of the block.
    for (int j = 0; j < i0; j++) {
      const double *d = kn_d + dist_col_start(j, n) + (i0 - j - 1);
      for (int r = 0; r < nr; r++)
        heap_offer(HEAP(i0 + r), d[r], j, OUT(i0 + r));
    }

    for (int i = i0; i < i1; i++) {

      // Earlier points within the block.
      for (int j = i0; j < i; j++)
        heap_offer(HEAP(i), kn_d[dist_col_start(j, n) + (i - j - 1)], j, OUT(i));

      if (kn_self) heap_offer(HEAP(i), 0.0, i, OUT(i));

      // Later points: column i, contiguous.
      const double *d = kn_d + dist_col_start(i, n);
      for (int j = i + 1; j < n; j++)
        heap_offer(HEAP(i), d[j - i - 1], j, OUT(i));
    }

    #undef HEAP
    #undef OUT

    // Is the first that is out a tie with the last that is in?
    int open = 0;
    for (int r = 0; r < nr && !kn_plain; r++) {
      double last = kn_dist[(size_t) (i0 + r) * k];
      if (is_tied(last, out[r])) { out[r] = last; open = 1; }
      else out[r] = -1;
    }
    if (open) settle_ties(i0, i1, out);

    for (int i = i0; i < i1; i++) {
      heap_sort (kn_dist + (size_t) i * k, kn_idx + (size_t) i * k, k);
      if (!kn_plain) order_ties(kn_dist + (size_t) i * k, kn_idx + (size_t) i * k, k);
    }
  }

  return NULL;
}


//------------------------------------------------------
// The k nearest neighbours of each of n points: idx and
// dist, n x k row-major, nearest first (those of a tie by
// index). With `include_self` = 1, each point counts among
// its own (k <= n); with 0 not (k <= n - 1). With
// KNN_NUMBERS not either, and ties are left as they are: the
// k smallest numbers, for who has no use for the indices.
//------------------------------------------------------
void knn_from_dist (
    const double *dist, int n, int k, int include_self,
    int *idx, double *dd, int n_threads ) {

  kn_n     = n;
  kn_k     = k;
  kn_self  = include_self == 1;
  kn_plain = include_self == KNN_NUMBERS;
  kn_d     = dist;
  kn_idx   = idx;
  kn_dist  = dd;

  run_parallel(knn_worker, n_threads, n);
}
