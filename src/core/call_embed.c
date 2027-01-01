// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The embeddings of distances by name: tsne(), umap(), largevis(), pacmap(),
// phate(), diffusion_map() and isomap() (plans/core_call.md, "Family B10, as
// built"). Ported from mieco's own R code (MIT, the owner's), the files of these
// names under R/, and pcoa_start() and its kin of R/ord_utils.r. The numbers are the
// kernels', whose files have the notices of what they follow.

#include "ord.h"
#include "call.h"
#include "embed.h"
#include "linalg.h"
#include "stats.h"
#include "pcoa.h"
#include "tsne.h"
#include "umap.h"
#include "pacmap.h"
#include "phate.h"
#include "diffusion_map.h"
#include "isomap.h"
#include "fixed_math.h"

#include <float.h>

#define SQRT_EPS 1.4901161193847656e-08   // sqrt(.Machine$double.eps)

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints    (size_t n) { return (int *)    mi_alloc(n + 1, sizeof(int)); }


//======================================================
// What they share: the distances, how to start, and the
// result.
//======================================================
enum { MATRIX, PCOA, RANDOM, SPECTRAL, NONE };
static const char *const STARTS[] = { "matrix", "pcoa", "random", "spectral", "none" };

typedef struct {
  mi_frame_t     f;
  mi_distances_t d;
  int            n, k, init;
  size_t         N;        // n x k
  double        *x;        // The coordinates.
  const mi_node *given;    // `init`, when it is a matrix.
} embed_t;

static double arg (const embed_t *e, const char *name, const char *msg, int whole, double lo, double hi) { return mi_ord_arg(&e->f, name, msg, whole, lo, hi); }

static void read_dm (embed_t *e) {
  const mi_node *x = mi_frame_value(&e->f, "dm");
  if (!x) mi_error("argument \"dm\" is missing, with no default");   // (R's own words.)
  mi_dist_read(x, "dm", &e->d);
  e->n = e->d.n;
}

static void apart (const embed_t *e) {
  double far = 0;
  for (size_t i = 0; i < (size_t) e->d.n_dist; i++) far = fmax(far, e->d.dm[i]);
  if (far <= 0) mi_input_error("dm", NULL, "`dm` must have at least one distance greater than 0.");
}

// ord_init_arg()
static void read_init (embed_t *e, int spectral) {
  const mi_node *x = mi_frame_value(&e->f, "init"), *dim = mi_node_attr(x, "dim");
  if ((dim && dim->n == 2) || mi_node_inherits(x, "data.frame")) { e->given = x; e->init = MATRIX; return; }
  const char *s = x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL;
  for (int k = PCOA; k <= (spectral ? SPECTRAL : RANDOM); k++) if (s && strcmp(s, STARTS[k]) == 0) { e->init = k; return; }
  mi_input_error("init", NULL, "`init` must be %s\"pcoa\", \"random\", or a numeric matrix.", spectral ? "\"spectral\", " : "");
}

// ord_init_matrix(); a constant column would stay so: its gradients are 0.
static void read_start (embed_t *e) {
  if (!e->given) return;
  size_t         n = (size_t) e->n;
  const mi_node *m = mi_node_inherits(e->given, "data.frame") ? mi_df_matrix(e->given) : e->given, *dim = mi_node_attr(m, "dim");
  int            ok = m && mi_is_numeric(m) && mi_int_of(dim, 0) == e->n && mi_int_of(dim, 1) == e->k, flat = 0;
  const double  *v  = ok ? mi_doubles(m) : NULL;
  for (size_t i = 0; ok && i < m->n; i++) ok = mi_isfinite(v[i]);
  if (!ok) mi_input_error("init", NULL, "`init` must be a numeric matrix with %d rows and %d columns, without NA or infinite values.", e->n, e->k);
  for (int j = 0; j < e->k && n >= 2; j++) {
    size_t i = 1;
    while (i < n && v[(size_t) j * n + i] == v[(size_t) j * n]) i++;
    flat |= i == n;
  }
  if (flat) mi_input_error("init", NULL, "`init` must not have a column whose values are all the same.");
  memcpy(e->x = doubles(m->n), v, m->n * sizeof(double));
}

static void check_axes (embed_t *e) {   // (Coordinates are indexed with ints.)
  if ((double) e->n * e->k > INT_MAX)
    mi_input_error("n_axes", NULL, "`n_axes` is too large: %d samples times `n_axes` dimensions must be at most %d.", e->n, INT_MAX);
  e->N = (size_t) e->n * (size_t) e->k;
}

static double *zeros (size_t N) { double *x = doubles(N); memset(x, 0, (N + 1) * sizeof(double)); return x; }

// pcoa_start(): the first k axes of the PCoA, or 0 where there are fewer.
static int pcoa_start (embed_t *e, const double *dm) {
  if (e->k > e->n - 1) return 0;
  int     steps, ok, all = 1;
  double *x = doubles(e->N), *eig = doubles((size_t) e->k);
  (void) pcoa_axes(dm, e->n, e->k, e->f.cpus, x, eig, doubles((size_t) e->k), &steps, &ok);
  for (int j = 0; j < e->k; j++) all &= eig[j] > (eig[0] > 0 ? SQRT_EPS * eig[0] : 0);
  if (all) e->x = x;
  return all;
}

// tsne_scale(): a power of 2 that brings the largest distance to [1, 2), so that
// arithmetic with absolute tolerances doesn't depend on the scale; and the distances
// for PCoA, whose squares could else underflow.
static double scale_of (const embed_t *e) {
  double top = 0;
  int    p   = 1;
  for (size_t i = 0; i < (size_t) e->d.n_dist; i++) if (e->d.dm[i] > top) top = e->d.dm[i];
  if (top > 0) (void) frexp(top, &p);
  p--;
  return ldexp(1, -(p < -1000 ? -1000 : p > 1000 ? 1000 : p));
}
static const double *scaled (const embed_t *e, double scale) {
  if (scale >= ldexp(1, -64) && scale <= ldexp(1, 64)) return e->d.dm;
  double *v = doubles((size_t) e->d.n_dist);
  for (size_t i = 0; i < (size_t) e->d.n_dist; i++) v[i] = e->d.dm[i] * scale;
  return v;
}

// umap()'s and largevis()'s start in whole steps of 2^-12, for coordinates of size 1 to 10. The layout
// is computed in single precision, and amplifies its last bit into another layout, so a
// start whose rounding errors reach across the edge between two single numbers gave one
// of two: on a grid, whose axes have eigenvalues that nearly tie and coordinates that are
// 0 but for rounding, in most runs, and on any table of some hundred samples in a few.
// An edge between two steps is that far from few coordinates: the errors are some 1e-9
// at most. (What is halfway, or below that by up to 1e-6 of a step, goes up. The steps
// are no more than the noise that a spectral start gets.) plans/perturbation.md,
// "UMAP's start".
static void in_steps (double *x, size_t N) {
  for (size_t i = 0; i < N; i++) x[i] = floor(x[i] * 4096 + 0.5 + 1e-6) / 4096;
}

// umap_pcoa_init(): that, with standard deviation `sd`.
static int scaled_start (embed_t *e, const double *dm, double sd) {
  if (!pcoa_start(e, dm)) return 0;
  double *x = doubles(e->N);
  umap_scale(e->x, e->n, e->k, sd, x);
  e->x = x;
  return 1;
}

// umap()'s and largevis()'s: the same, in steps.
static int stepped_start (embed_t *e, const double *dm, double sd) {
  if (!scaled_start(e, dm, 1)) return 0;
  in_steps(e->x, e->N);
  for (size_t i = 0; i < e->N; i++) e->x[i] *= sd;
  return 1;
}

// Uniform (`kind` 0) or normal (1) values, times `by`.
static double *random_start (const embed_t *e, int kind, double by) {
  double *x = doubles(e->N);
  umap_rand((ptrdiff_t) e->N, kind, e->f.seed, x);
  for (size_t i = 0; i < e->N; i++) x[i] = by * x[i];
  return x;
}

// Centred, with the signs that ord_flip() gives; or the error of coordinates that
// are none.
static void finish (embed_t *e, const char *what, const char *tries) {
  double *x = doubles(e->N), *c = doubles((size_t) e->k), *s = doubles((size_t) e->k);
  for (size_t i = 0; i < e->N; i++) if (!mi_isfinite(e->x[i]))
    mi_input_error("learning_rate", NULL, "%s diverged: coordinates became infinite or NaN. Try a smaller %s.", what, tries);
  if (!e->n) return;
  mi_scale(e->x, (size_t) e->n, (size_t) e->k, 1, 0, x, c, s);
  mi_ord_flip(x, e->n, e->k);
  e->x = x;
}

static mi_node *result (const embed_t *e, const char *prefix, const double *eig, const double *prop) {
  return mi_ord_new(e->f.fn, e->x, e->n, e->k, mi_dist_labels(&e->d), mi_axis_names(prefix, e->k), eig, prop);
}
static mi_node *end (const embed_t *e, mi_node *out) {
  mi_ord_end(&e->f, out, mi_own_title(mi_frame_value(&e->f, "dm")), NULL);
  return out;
}
static mi_node *membership (const embed_t *e, const int *m) {
  mi_node       *x      = mi_ints(m, e->n);
  const mi_node *labels = mi_dist_labels(&e->d);
  if (labels) mi_set(x, "names", mi_result_node(labels));
  return x;
}

// say_auto(): what "auto" chose, `value` (shown as `line` has it, and recorded as
// `record`), and why.
static void say (embed_t *e, const char *name, mi_node *value, const char *shown, const char *why, mi_node *record) {
  if (record) mi_node_set_attr(NULL, value, ".record", record);
  mi_say_chosen(&e->f, name, mi_text("%s = %s%s%s.", name, shown, why ? ": " : "", why ? why : ""), value);
}
static void say_int (embed_t *e, const char *name, int v, const char *why) { say(e, name, mi_int(v), mi_text("%d", v), why, NULL); }
static void say_4 (embed_t *e, const char *name, double v, const char *why) {
  double r = mi_fprec(v, 4);
  say(e, name, mi_dbl(r), mi_format(r), why, mi_dbl(v));
}

// `n_neighbors`, a whole number from `least` or "auto" (`dflt`); more than `most`
// is too many for these samples: the warning is `line`, of what was given and the
// numbers that follow.
static int neighbors (const embed_t *e, int least, int dflt, int *is_auto) {
  *is_auto = mi_is_auto(mi_frame_value(&e->f, "n_neighbors"));
  return *is_auto ? dflt : (int) arg(e, "n_neighbors", mi_text("`n_neighbors` must be a whole number of at least %d, or \"auto\".", least), 1, least, INFINITY);
}
static const char *asked_neighbors (const embed_t *e) { return mi_format(mi_doubles(mi_frame_value(&e->f, "n_neighbors"))[0]); }

// Of the graphs that link a sample with its nearest others, at most n - 1.
static int fit_neighbors (embed_t *e, int k, int is_auto, int dflt) {
  int most = e->n - 1;
  if (e->n < 2) return k;
  if (k > most) {
    if (!is_auto) mi_warning("`n_neighbors` = %s is more than the %d other samples; using %d.", asked_neighbors(e), most, most);
    k = most;
  }
  if (is_auto) say_int(e, "n_neighbors", k, k < dflt ? mi_text("there are %d other samples", most) : NULL);
  return k;
}

static int begin (embed_t *e, const char *fn, const mi_node *args) {
  memset(e, 0, sizeof(*e));
  mi_frame_begin(&e->f, fn, args);
  if (mi_split_given(&e->f)) return 1;
  mi_check_arg(&e->f, "cpus");
  int random = mi_frame_value(&e->f, "seed") != NULL;
  if (random) mi_check_arg(&e->f, "seed");
  e->k = mi_ord_axes(&e->f);
  if (random) (void) mi_at_most(e->k, "n_axes", 1000000);   // (The others have fewer than there are samples.)
  return 0;
}
#define BEGIN(e, fn) do { if (begin(&(e), fn, args)) return mi_split_run(&(e).f); } while (0)
#define SPLIT_CPUS   MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END


//======================================================
// tsne()
//======================================================
static const mi_arg_t ARGS_TSNE[] = {
  MI_ARG("dm"), MI_ARG_INT("n_axes", 2), MI_ARG_STR("perplexity", "auto"), MI_ARG_DBL("theta", 0.5), MI_ARG_STR("gradient", "auto"), MI_ARG_STR("init", "pcoa"),
  MI_ARG_INT("max_iters", 1000), MI_ARG_DBL("early_exaggeration", 12), MI_ARG_STR("learning_rate", "auto"), MI_ARG_INT("seed", 0), MI_ARG_NULL("data"), SPLIT_CPUS };

// The distances to the 24 bits of single precision, whatever their size. The first
// iterations of t-SNE amplify a last bit of any distance into another layout, and a
// distance made of logarithms, or summed in another order, has another last bit: of
// what is rounded here nothing is left (plans/perturbation.md, "t-SNE's distances").
// (scikit-learn is the precedent: it rounds their squares.) What is halfway between two,
// or below that by up to 1,024 last bits, some 1e-13, goes up: whole numbers beyond
// 2^24 are halfway.
// In place, where the distances were a matrix. Those of a `dist` object are the caller's
// own numbers, which another copy is made of.
static void to_single (embed_t *e) {
  size_t  N = (size_t) e->d.n_dist;
  double *v = e->d.own ? e->d.own : doubles(N);
  for (size_t i = 0; i < N; i++) {   // (Numbers from 0 to 1e150: mi_dist_read().)
    uint64_t u = (fx_bits(e->d.dm[i]) + ((uint64_t) 1 << 28) + 1024) & ~(((uint64_t) 1 << 29) - 1);
    v[i] = fx_double(u);
  }
  e->d.dm = v;
}

static int is_word (const mi_node *x, const char *s) { return x->type == MI_T_STRING && x->n == 1 && !x->n_attr && x->v.s[0] && strcmp(x->v.s[0], s) == 0; }

static mi_node *run_tsne (const mi_node *args) {

  static const char *const GRADIENTS[] = { "auto", "exact", "barnes_hut" };
  embed_t e;
  BEGIN(e, "tsne");
  const mi_node *grad = mi_frame_value(&e.f, "gradient");
  int    perp_auto = mi_is_auto(mi_frame_value(&e.f, "perplexity")), lr_auto = is_word(mi_frame_value(&e.f, "learning_rate"), "auto"), g = 0;
  double perp  = perp_auto ? 30 : arg(&e, "perplexity", "`perplexity` must be a number of at least 1, or \"auto\".", 0, 1, INFINITY);
  double theta = arg(&e, "theta", "`theta` must be a number from 0 to 1.", 0, 0, 1);
  int    iters = (int) arg(&e, "max_iters", "`max_iters` must be a whole number of at least 1.", 1, 1, INFINITY);
  double early = arg(&e, "early_exaggeration", "`early_exaggeration` must be a number of at least 1.", 0, 1, INFINITY), rate = 0;
  if (!lr_auto) rate = arg(&e, "learning_rate", "`learning_rate` must be \"auto\" or a number greater than 0.", 0, DBL_MIN, INFINITY);
  while (g < 3 && !(grad->type == MI_T_STRING && grad->n == 1 && grad->v.s[0] && strcmp(grad->v.s[0], GRADIENTS[g]) == 0)) g++;
  if (g == 3) mi_input_error("gradient", NULL, "`gradient` must be \"auto\", \"exact\", or \"barnes_hut\".");
  if (g == 2 && e.k > 3) mi_input_error("gradient", NULL, "`gradient = \"barnes_hut\"` supports at most `n_axes = 3` dimensions.");
  read_init(&e, 0);
  read_dm(&e);
  to_single(&e);   // (Here alone: before the neighbours, the start and the affinities.)
  check_axes(&e);
  read_start(&e);
  int n = e.n, k = e.k;

  // Each sample needs at least 3 * perplexity neighbours.
  double most = (n - 1) / 3.0 > 1 ? (n - 1) / 3.0 : 1;
  if (perp > most) {
    if (!perp_auto) mi_warning("`perplexity` reduced from %g to %g, the most that %d samples allow.", perp, most, n);
    perp = most;
  }
  if (perp_auto) say_4(&e, "perplexity", perp, perp < 30 ? mi_text("the most that %d samples allow, (n - 1) / 3", n) : NULL);
  int exact = g == 1 || (g == 0 && (k > 3 || n <= 500));
  if (g == 0) say(&e, "gradient", mi_string(GRADIENTS[2 - exact]), GRADIENTS[2 - exact], k > 3 ? mi_text("%d axes", k) : mi_text("%d samples", n), NULL);
  if (lr_auto) {
    rate = n / early / 4 > 50 ? n / early / 4 : 50;
    say_4(&e, "learning_rate", rate, mi_text("the larger of %d / %s and 50", n, mi_format(early * 4)));
  }

  tsne_result_t r;
  memset(&r, 0, sizeof(r));
  if (n < 2) {   // Nothing to embed.
    if (e.init != MATRIX) e.init = NONE;
    e.x = zeros(e.N);
  }
  else {
    double      scale = scale_of(&e), *dense = exact ? doubles((size_t) e.d.n_dist) : NULL;
    int         start = 0, K = exact ? 0 : (int) (n - 1 < floor(3 * perp + 1) ? n - 1 : floor(3 * perp + 1));
    tsne_csr_t  sp    = { NULL, NULL, NULL };
    if (e.init == PCOA) { if (pcoa_start(&e, scaled(&e, scale))) start = 1; else e.init = RANDOM; }
    if (e.init == RANDOM) start = 2;
    tsne_p(e.d.dm, n, perp, K, 0, scale, e.f.cpus, dense, exact ? NULL : &sp);
    tsne_opts_t o = {
      .n = n, .k = k, .max_iters = iters, .exag_iter = 250, .n_threads = e.f.cpus, .n_iter_check = 50, .no_progress = 300, .center = 1, .start = start,
      .seed = e.f.seed, .theta = theta, .exaggeration = early, .lr = rate, .min_grad = 1e-7, .momentum = { 0.5, 0.8 } };
    r.points = doubles(e.N);
    r.grad   = doubles(e.N);
    tsne_run(&o, dense, &sp, start < 2 ? e.x : NULL, &r);
    if (r.diverged)
      mi_input_error("learning_rate", NULL, "t-SNE diverged: coordinates became infinite or NaN. Try a smaller `learning_rate` or `early_exaggeration`.");
    e.x = r.points;
    mi_ord_flip(e.x, n, k);
  }
  mi_node *out = result(&e, "TSNE", NULL, NULL);
  mi_set(out, "kl_divergence", mi_dbl(r.kl));
  mi_set(out, "perplexity",    mi_dbl(perp));
  mi_set(out, "init",          mi_string(STARTS[e.init]));
  mi_set(out, "n_iters",       mi_int(r.n_iter));
  mi_set(out, "learning_rate", mi_dbl(rate));
  mi_set(out, "gradient",      mi_string(GRADIENTS[2 - exact]));
  return end(&e, out);
}


//======================================================
// umap()
//======================================================
static const mi_arg_t ARGS_UMAP[] = {
  MI_ARG("dm"), MI_ARG_INT("n_axes", 2), MI_ARG_STR("n_neighbors", "auto"), MI_ARG_DBL("min_dist", 0.1), MI_ARG_DBL("spread", 1), MI_ARG_STR("n_epochs", "auto"),
  MI_ARG_DBL("learning_rate", 1), MI_ARG_DBL("negative_sample_rate", 5), MI_ARG_DBL("repulsion_strength", 1), MI_ARG_DBL("set_op_mix_ratio", 1),
  MI_ARG_DBL("local_connectivity", 1), MI_ARG_DBL("bandwidth", 1), MI_ARG_STR("init", "spectral"), MI_ARG_INT("seed", 0), MI_ARG_NULL("data"), SPLIT_CPUS };

#define POSITIVE(name) "`" name "` must be a number greater than 0.", 0, DBL_MIN, INFINITY

static mi_node *run_umap (const mi_node *args) {

  embed_t      e;
  umap_graph_t g;
  int          nn_auto, epochs_auto, epochs = 0;
  BEGIN(e, "umap");
  int    nn       = neighbors(&e, 2, 15, &nn_auto);
  double min_dist = arg(&e, "min_dist", "`min_dist` must be a number of at least 0.", 0, 0, INFINITY), spread = arg(&e, "spread", POSITIVE("spread"));
  double rate     = arg(&e, "learning_rate", POSITIVE("learning_rate")), negative = arg(&e, "negative_sample_rate", POSITIVE("negative_sample_rate"));
  double repulse  = arg(&e, "repulsion_strength", "`repulsion_strength` must be a number of at least 0.", 0, 0, INFINITY);
  double mix      = arg(&e, "set_op_mix_ratio", "`set_op_mix_ratio` must be a number from 0 to 1.", 0, 0, 1);
  double local    = arg(&e, "local_connectivity", "`local_connectivity` must be a number of at least 1.", 0, 1, INFINITY);
  double band     = arg(&e, "bandwidth", POSITIVE("bandwidth")), a, b;
  epochs_auto = mi_is_auto(mi_frame_value(&e.f, "n_epochs"));
  if (!epochs_auto) epochs = (int) arg(&e, "n_epochs", "`n_epochs` must be \"auto\" or a whole number of at least 0.", 1, 0, INFINITY);
  read_init(&e, 1);
  read_dm(&e);
  read_start(&e);
  check_axes(&e);
  int n = e.n, k = e.k;
  if (2 * (double) n * ((nn < n ? nn : n) - 1) > INT_MAX) mi_input_error("n_neighbors", NULL, "`n_neighbors` is too large for %d samples.", n); // # nocov
  if (nn_auto && n >= 2) {
    nn = n < 15 ? n : 15;
    say_int(&e, "n_neighbors", nn, n < 15 ? mi_text("there are %d samples", n) : NULL);
  }
  if (epochs_auto) {
    epochs = n <= 10000 ? 500 : 200;
    if (n >= 2) say_int(&e, "n_epochs", epochs, n <= 10000 ? "up to 10,000 samples" : "over 10,000 samples");
  }
  umap_ab(spread, min_dist, &a, &b);

  if (n < 2) {
    if (e.init != MATRIX) { e.init = NONE; e.x = zeros(e.N); }
  }
  else {
    if (nn > n) nn = n;
    umap_graph(e.d.dm, n, nn, local, band, mix, e.f.cpus, ints((size_t) n * (size_t) nn), doubles((size_t) n * (size_t) nn), doubles((size_t) n), doubles((size_t) n), &g);
    if (e.init == SPECTRAL) {
      if (n < 3 || k > n - 2) e.init = RANDOM;
      else if (g.n_components > 1) e.init = stepped_start(&e, e.d.dm, 1) ? PCOA : RANDOM;
      else {
        double top = 0, *noise = random_start(&e, 1, 1e-4);
        e.x = doubles(e.N);
        if (!umap_spectral(g.p, g.j, g.x, n, k, e.f.cpus, e.x, doubles((size_t) k)))
          mi_warning("Spectral initialization did not converge; coordinates may be inexact."); // # nocov
        for (size_t i = 0; i < e.N; i++) if (fabs(e.x[i]) > top) top = fabs(e.x[i]);
        for (size_t i = 0; i < e.N; i++) e.x[i] *= 10 / top;
        in_steps(e.x, e.N);
        for (size_t i = 0; i < e.N; i++) e.x[i] += noise[i];
      }
    }
    else if (e.init == PCOA && !stepped_start(&e, e.d.dm, 1e-4)) e.init = RANDOM;
    if (e.init == RANDOM) e.x = random_start(&e, 0, 1);
    if (epochs > 0) {
      const double opt[] = { rate, negative, 0.5, 0.9, 1e-7 };
      double      *x = doubles(e.N);
      umap_sgd(g.p, g.j, g.x, n, e.x, k, epochs, (float) a, (float) b, (float) repulse, opt, e.f.seed, NULL, e.f.cpus, x);
      e.x = x;
    }
  }
  finish(&e, "UMAP", "`learning_rate` or `repulsion_strength`");
  mi_node *out = result(&e, "UMAP", NULL, NULL);
  mi_set(out, "a",           mi_dbl(a));
  mi_set(out, "b",           mi_dbl(b));
  mi_set(out, "init",        mi_string(STARTS[e.init]));
  mi_set(out, "n_epochs",    mi_int(epochs));
  mi_set(out, "n_neighbors", mi_int(nn));
  return end(&e, out);
}


//======================================================
// largevis()
//======================================================
static const mi_arg_t ARGS_LARGEVIS[] = {
  MI_ARG("dm"), MI_ARG_INT("n_axes", 2), MI_ARG_STR("perplexity", "auto"), MI_ARG_STR("n_neighbors", "auto"), MI_ARG_STR("n_epochs", "auto"), MI_ARG_DBL("learning_rate", 1),
  MI_ARG_DBL("negative_sample_rate", 5), MI_ARG_DBL("repulsion_strength", 7), MI_ARG_STR("init", "pcoa"), MI_ARG_INT("seed", 0), MI_ARG_NULL("data"), SPLIT_CPUS };

static mi_node *run_largevis (const mi_node *args) {

  embed_t     e;
  int         nn_auto, epochs = 0;
  const char *why;
  BEGIN(e, "largevis");
  int    perp_auto = mi_is_auto(mi_frame_value(&e.f, "perplexity")), epochs_auto = mi_is_auto(mi_frame_value(&e.f, "n_epochs"));
  double perp = perp_auto ? 0 : arg(&e, "perplexity", "`perplexity` must be a number of at least 1, or \"auto\".", 0, 1, INFINITY), most;
  int    nn   = neighbors(&e, 2, 0, &nn_auto);
  if (!perp_auto && !nn_auto && perp > nn - 1)
    mi_input_error("n_neighbors", NULL, "`n_neighbors` must be more than `perplexity` (it counts the sample itself), and is best 3 times it.");
  if (!epochs_auto) epochs = (int) arg(&e, "n_epochs", "`n_epochs` must be \"auto\" or a whole number of at least 0.", 1, 0, INFINITY);
  double rate    = arg(&e, "learning_rate", POSITIVE("learning_rate")), negative = arg(&e, "negative_sample_rate", POSITIVE("negative_sample_rate"));
  double repulse = arg(&e, "repulsion_strength", "`repulsion_strength` must be a number of at least 0.", 0, 0, INFINITY);
  read_init(&e, 0);
  read_dm(&e);
  check_axes(&e);
  read_start(&e);
  int n = e.n, k = e.k;

  // The neighbourhood's size: 3 neighbours per unit of perplexity, as far as the
  // samples allow.
  if (nn_auto) {
    most = (n - 1) / 3.0 > 1 ? (n - 1) / 3.0 : 1;
    why  = mi_text("the most that %d samples allow, (n - 1) / 3", n);
  }
  else {
    if (nn > n) nn = n;
    if (nn < 2) nn = 2;
    most = !perp_auto ? nn - 1 : nn / 3.0 > 1 ? nn / 3.0 : 1;
    why  = mi_text("a third of `n_neighbors` = %d", nn);
  }
  if (perp_auto) {
    perp = most < 50 ? most : 50;
    if (n >= 2) say_4(&e, "perplexity", perp, perp < 50 ? why : NULL);
  }
  else if (perp > most) {
    mi_warning("`perplexity` reduced from %g to %g, the most that %d samples allow.", perp, most, n);
    perp = most;
  }
  if (nn_auto) {
    double near = floor(3 * perp + 1e-9);
    if (near > n) near = n;
    nn = near > 2 ? (int) near : 2;
    if (n >= 2) say_int(&e, "n_neighbors", nn, "3 times the perplexity");
  }
  if (2 * (double) n * (nn - 1) > INT_MAX) mi_input_error("n_neighbors", NULL, "`n_neighbors` is too large for %d samples.", n); // # nocov

  if (n < 2) {
    if (e.init != MATRIX) { e.init = NONE; e.x = zeros(e.N); }
  }
  else {
    // Affinities, as tsne()'s, over the neighbours.
    double     scale = scale_of(&e), top = 0;
    tsne_csr_t g;
    tsne_p(e.d.dm, n, perp, nn - 1, MI_NA_INT, scale, e.f.cpus, NULL, &g);
    if (epochs_auto) {   // (An epoch samples sum(p) / max(p) edges, and sum(p) is 1.)
      for (int i = 0; i < g.ptr[n]; i++) if (g.val[i] > top) top = g.val[i];
      double m = nearbyint(10000.0 * n * top);
      epochs = m > 1 ? (int) m : 1;
      say_int(&e, "n_epochs", epochs, "about 10,000 neighbour pairs sampled per sample");
    }
    if (e.init == PCOA && !stepped_start(&e, scaled(&e, scale), 1e-4)) e.init = RANDOM;
    if (e.init == RANDOM) e.x = random_start(&e, 1, 1e-4);
    if (epochs > 0) {
      const double opt[] = { rate, negative, 0.5, 0.9, 1e-7 };
      double      *x = doubles(e.N);
      largevis_sgd(g.ptr, g.col, g.val, n, e.x, k, epochs, (float) repulse, opt, e.f.seed, NULL, e.f.cpus, x);
      e.x = x;
    }
  }
  finish(&e, "LargeVis", "`learning_rate` or `repulsion_strength`");
  mi_node *out = result(&e, "LargeVis", NULL, NULL);
  mi_set(out, "init",        mi_string(STARTS[e.init]));
  mi_set(out, "n_epochs",    mi_int(epochs));
  mi_set(out, "perplexity",  mi_dbl(perp));
  mi_set(out, "n_neighbors", mi_int(nn));
  return end(&e, out);
}


//======================================================
// pacmap()
//======================================================
static const mi_arg_t ARGS_PACMAP[] = {
  MI_ARG("dm"), MI_ARG_INT("n_axes", 2), MI_ARG_INT("n_neighbors", 10), MI_ARG_DBL("mn_ratio", 0.5), MI_ARG_DBL("fp_ratio", 2), MI_ARG_INT("n_iters", 450),
  MI_ARG_STR("init", "pcoa"), MI_ARG_DBL("learning_rate", 1), MI_ARG_INT("seed", 0), MI_ARG_NULL("data"), SPLIT_CPUS };

// pacmap_phases(): the iterations of its three phases, and all.
static void read_phases (const embed_t *e, int *ph) {
  static const char *const MSG = "`n_iters` must be a whole number of at least 0, or three of them.";
  const mi_node *x = mi_frame_value(&e->f, "n_iters");
  if (!mi_is_numeric(x) || (x->n != 1 && x->n != 3)) mi_input_error("n_iters", NULL, "%s", MSG);
  const double *v = mi_doubles(x);
  double        all = 0;
  for (size_t j = 0; j < x->n; j++) {
    if (!mi_isfinite(v[j]) || v[j] < 0 || floor(v[j]) != v[j]) mi_input_error(NULL, NULL, "%s", MSG);
    ph[j] = v[j] > INT_MAX ? INT_MAX : (int) v[j];
    all  += ph[j];
  }
  if (all > INT_MAX) mi_input_error("n_iters", NULL, "%s", MSG);
  ph[3] = (int) all;
  if (x->n == 1) { ph[0] = ph[1] = 100; ph[2] = ph[3] > 200 ? ph[3] - 200 : 0; }
}

// pacmap_counts(): each sample's near, mid-near and further pairs.
static void pair_counts (int n, int nn, double mn_ratio, double fp_ratio, int *counts) {
  double mn = nearbyint(nn * mn_ratio), fp = nearbyint(nn * fp_ratio), nb = nn < n - 1 ? nn : n - 1;
  if (fp > n - 1 - nb) fp = n - 1 - nb;
  if (mn > n - 1)      mn = n - 1;
  if (nb + mn + fp >= n) {
    double r = n / (1 + mn_ratio + fp_ratio);
    nb = floor(r);
    mn = floor(r * mn_ratio);
    fp = floor(r * fp_ratio);
  }
  if (fp > n - 1 - nb) fp = n - 1 - nb;   // (So that drawing further pairs ends.)
  if (nb < 1 || fp < 1)
    mi_input_error("n_neighbors", NULL, "Too few samples (%d) for PaCMAP: with these `n_neighbors`, `mn_ratio` and `fp_ratio`, each sample would get no %s pairs.",
                   n, nb < 1 ? "neighbour" : "further");
  if (mn > n - 6) mn = n - 6;
  counts[0] = (int) nb;
  counts[1] = mn > 0 ? (int) mn : 0;
  counts[2] = (int) fp;
}

static mi_node *run_pacmap (const mi_node *args) {

  embed_t e;
  int     ph[4], counts[3] = { 0, 0, 0 };
  BEGIN(e, "pacmap");
  int    nn       = (int) arg(&e, "n_neighbors", "`n_neighbors` must be a whole number of at least 1.", 1, 1, INFINITY);
  double mn_ratio = arg(&e, "mn_ratio", "`mn_ratio` must be a number of at least 0.", 0, 0, INFINITY);
  double fp_ratio = arg(&e, "fp_ratio", POSITIVE("fp_ratio")), rate = arg(&e, "learning_rate", POSITIVE("learning_rate"));
  read_phases(&e, ph);
  read_init(&e, 0);
  read_dm(&e);
  read_start(&e);
  check_axes(&e);
  int n = e.n, k = e.k;
  if (n >= 2) pair_counts(n, nn, mn_ratio, fp_ratio, counts);

  if (n < 2) {
    if (e.init != MATRIX) { e.init = NONE; e.x = zeros(e.N); }
  }
  else {
    if ((double) n * ((double) counts[0] + counts[1] + counts[2]) > INT_MAX) // # nocov start: needs millions of samples
      mi_input_error(NULL, NULL, "Too many pairs: %d samples times %d pairs per sample.", n, counts[0] + counts[1] + counts[2]); // # nocov end
    int *pairs[3], extra = counts[0] + 50 < n - 1 ? counts[0] + 50 : n - 1;
    for (int c = 0; c < 3; c++) pairs[c] = ints((size_t) n * (size_t) counts[c]);
    pacmap_pairs(e.d.dm, n, counts[0], extra, counts[1], counts[2], e.f.seed, NULL, NULL, 0, e.f.cpus, pairs[0], pairs[1], pairs[2]);
    if (e.init == PCOA) {
      if (!pcoa_start(&e, e.d.dm)) e.init = RANDOM;
      else for (size_t i = 0; i < e.N; i++) e.x[i] = 0.01 * e.x[i];
    }
    if (e.init == RANDOM) {
      rng_t r;
      rng_seed(&r, (uint64_t) e.f.seed, 0);
      e.x = doubles(e.N);
      for (size_t i = 0; i < e.N; i++) e.x[i] = 1e-4 * rng_norm(&r);
    }
    const int *const all[3] = { pairs[0], pairs[1], pairs[2] };
    double          *x = doubles(e.N);
    pacmap_layout(all, counts, e.x, n, k, ph[0], ph[1], ph[3], rate, e.f.cpus, x);
    e.x = x;
  }
  finish(&e, "PaCMAP", "`learning_rate`");
  mi_node *out = result(&e, "PaCMAP", NULL, NULL);
  mi_set(out, "init",        mi_string(STARTS[e.init]));
  mi_set(out, "n_iters",     mi_int(ph[3]));
  mi_set(out, "n_neighbors", mi_int(counts[0]));
  mi_set(out, "n_mid_near",  mi_int(counts[1]));
  mi_set(out, "n_further",   mi_int(counts[2]));
  mi_set(out, "mn_ratio",    mi_dbl(mn_ratio));
  mi_set(out, "fp_ratio",    mi_dbl(fp_ratio));
  return end(&e, out);
}


//======================================================
// phate()
//======================================================
static const mi_arg_t ARGS_PHATE[] = {
  MI_ARG("dm"), MI_ARG_INT("n_axes", 2), MI_ARG_STR("n_neighbors", "auto"), MI_ARG_DBL("decay", 40), MI_ARG_STR("t", "auto"), MI_ARG_DBL("gamma", 1), MI_ARG_NULL("data"),
  SPLIT_CPUS };

// x (n x k) with each column's mean 0, and of length 1 in all.
static double *unit (const double *x, int n, int k) {
  size_t  N = (size_t) n * (size_t) k;
  double *y = doubles(N), *sq = doubles(N);
  for (int j = 0; j < k; j++) {
    const double *v = x + (size_t) j * (size_t) n;
    double        m = mi_mean(v, (size_t) n, 0);
    for (int i = 0; i < n; i++) y[(size_t) j * (size_t) n + (size_t) i] = v[i] - m;
  }
  for (size_t i = 0; i < N; i++) sq[i] = y[i] * y[i];
  double len = sqrt(mi_sum(sq, N, 0));
  for (size_t i = 0; i < N; i++) y[i] /= len;
  return y;
}

// The potential distances in whole steps of 2^-30 of the largest (to 2^-29: a power of
// 2). A start as symmetric as the data (a grid, a cube, samples all as far from each
// other) is a saddle of the stress, from which the MDS leaves in the direction that the
// last bits have, and so to one of several layouts. In steps, distances that are the
// same but for rounding are the same bits, and all that follows is arithmetic that is
// the same everywhere. Finer than single precision, tsne()'s, so that any other layout
// stays as it is, to 1e-9. plans/perturbation.md, "PHATE's saddles".
static void steps_of (double *V, size_t M) {
  double far = 0;
  int    e;
  for (size_t i = 0; i < M; i++) if (V[i] > far) far = V[i];
  (void) frexp(far * (1 + 1e-9), &e);
  if (e < -900) return;   // (Steps that no double has; and nothing else has such distances.) # nocov
  double step = ldexp(1, e - 30);
  for (size_t i = 0; i < M; i++) V[i] = floor(V[i] / step + 0.5 + 1e-6) * step;
}

// The PCoA of the potential distances is the start of a metric MDS, which is turned
// to lie as it did. (V is rounded where it is: there are n^2 / 2 of them.)
void phate_embed (double *V, int n, int k, int cpus, double *points, double *stress, int *converged, int *iters) {
  size_t  N = (size_t) n * (size_t) k;
  double *pc = doubles(N), *eig = doubles((size_t) k), *y0 = doubles(N), *fit = doubles(N);
  int     q = 0, *at = ints((size_t) k), steps, ok;
  steps_of(V, (size_t) n * (size_t) (n - 1) / 2);
  (void) pcoa_axes(V, n, k, cpus, pc, eig, doubles((size_t) k), &steps, &ok);
  for (int j = 0; j < k; j++) if (eig[j] > SQRT_EPS * eig[0]) {
    double s = sqrt(eig[j]);
    for (int i = 0; i < n; i++) y0[(size_t) q * (size_t) n + (size_t) i] = -pc[(size_t) j * (size_t) n + (size_t) i] * s;
    at[q++] = j;
  }
  mi_smacof_t s = { 0, 3000, 0, cpus, 1, 0, 0, 1e-6, y0, fit, 0, 0, 0, 0, 0 };
  mi_smacof(V, n, q, &s);

  size_t  Q = (size_t) q;
  double *y = unit(fit, n, q), *S = doubles(Q * Q), *d = doubles(Q), *u = doubles(Q * Q), *v = doubles(Q * Q), *turn = doubles(Q * Q);
  la_crossprod(unit(y0, n, q), n, q, y, q, S);
  if (la_svd(S, q, q, d, u, v)) mi_error("infinite or missing values in 'x'"); // # nocov
  la_tcrossprod(v, q, q, u, q, turn);
  la_matmul(y, n, q, turn, q, fit);
  double size = mi_sum(d, Q, 0);
  memset(points, 0, N * sizeof(double));
  for (int j = 0; j < q; j++) for (int i = 0; i < n; i++) points[(size_t) at[j] * (size_t) n + (size_t) i] = size * fit[(size_t) j * (size_t) n + (size_t) i];
  *stress    = s.stress;
  *converged = s.converged;
  *iters     = s.iters;
}

static mi_node *run_phate (const mi_node *args) {

  embed_t e;
  int     nn_auto, iters = 0, converged = 1, parts = 0, *part;
  BEGIN(e, "phate");
  int    nn     = neighbors(&e, 1, 5, &nn_auto), t_auto = mi_is_auto(mi_frame_value(&e.f, "t"));
  int    t      = t_auto ? 0 : (int) arg(&e, "t", "`t` must be a whole number of at least 1, or \"auto\".", 1, 1, INFINITY);
  double decay  = arg(&e, "decay", POSITIVE("decay")), gamma = arg(&e, "gamma", "`gamma` must be a number from -1 to 1.", 0, -1, 1), stress = 0, *entropy = NULL, top = 0;
  if (gamma > 0.99 && gamma < 1) {
    mi_warning("`gamma` = %s is between 0.99 and 1; using 0.99.", mi_format(gamma));
    gamma = 0.99;
  }
  read_dm(&e);
  int n = e.n, most = n - 2 > 1 ? n - 2 : 1;
  if (e.k > n - 1) e.k = n - 1;
  if (e.k < 0) e.k = 0;
  if (nn > most && n >= 2) {   // (PHATE's limit, but for two samples.)
    if (!nn_auto) mi_warning("`n_neighbors` = %s is too many for %d samples; using %d.", asked_neighbors(&e), n, most);
    nn = most;
  }
  if (nn_auto && n >= 2) say_int(&e, "n_neighbors", nn, nn < 5 ? mi_text("there are %d samples", n) : NULL);

  e.N  = (size_t) n * (size_t) e.k;
  e.x  = zeros(e.N);
  part = ints((size_t) n);
  if (n < 2) {   // No dimensions, and no walk.
    for (int i = 0; i < n; i++) part[i] = i + 1;
    nn = 0;
    t  = MI_NA_INT;
  }
  else {
    size_t  M = (size_t) e.d.n_dist;
    double *V = doubles(M), far;
    int     vne_ok;
    apart(&e);
    if (t_auto) entropy = doubles(100);
    t   = phate_diffuse(e.d.dm, n, nn, decay, t, 100, (1 - gamma) / 2, e.f.cpus, part, entropy, &vne_ok);
    top = phate_potential(t, e.f.cpus, V);
    if (!vne_ok) mi_warning("The eigenvalues of the diffusion operator did not converge; `t` may be off."); // # nocov
    if (t_auto) say_int(&e, "t", t, "the knee of the von Neumann entropy");
    // After enough steps, what is left of the potential distances is rounding.
    far = V[0];
    for (size_t i = 0; i < M; i++) if (V[i] > far) far = V[i];
    if (far <= 1e-12 * top)
      mi_input_error("t", NULL, "After `t` = %d steps, the random walk no longer depends on where it started, so all samples would be in one place. Use a smaller `t`.", t);
    for (int i = 0; i < n; i++) if (part[i] > parts) parts = part[i];
    if (parts > 1)
      mi_warning("The neighbor graph has %d connected components; how far apart they are placed is arbitrary. Increase `n_neighbors` to avoid this.", parts);
    phate_embed(V, n, e.k, e.f.cpus, e.x, &stress, &converged, &iters);
  }
  for (int i = 0; i < n; i++) if (part[i] > parts) parts = part[i];

  mi_node *out = result(&e, "PHATE", NULL, NULL);
  mi_set(out, "t",           mi_int(t));
  mi_set(out, "n_neighbors", mi_int(nn));
  mi_set(out, "decay",       mi_dbl(decay));
  mi_set(out, "gamma",       mi_dbl(gamma));
  mi_set(out, "stress",      mi_dbl(stress));
  mi_set(out, "converged",   mi_flag(converged != 0));
  mi_set(out, "n_iters",     mi_int(iters));
  mi_set(out, "components",  mi_int(parts));
  mi_set(out, "membership",  membership(&e, part));
  mi_set(out, "entropy",     entropy ? mi_numbers(entropy, 100, NULL) : NULL);
  return end(&e, out);
}


//======================================================
// diffusion_map()
//======================================================
static const mi_arg_t ARGS_DIFFUSION[] = {
  MI_ARG("dm"), MI_ARG_INT("n_axes", 3), MI_ARG_STR("n_neighbors", "auto"), MI_ARG_STR("kernel", "gaussian"), MI_ARG_STR("epsilon", "bgh"), MI_ARG_DBL("alpha", 0.5),
  MI_ARG_DBL("t", 1), MI_ARG_NULL("data"), SPLIT_CPUS };

static mi_node *run_diffusion (const mi_node *args) {

  static const char *const KERNELS[] = { "gaussian", "adaptive", "umap" };
  embed_t e;
  int     nn_auto, kernel = -1, hits = 0, m = 0, parts, *part;
  double  epsilon = MI_NA_REAL, *eig = NULL;
  BEGIN(e, "diffusion_map");
  const mi_node *x = mi_frame_value(&e.f, "kernel"), *eps = mi_frame_value(&e.f, "epsilon");
  if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0] && *x->v.s[0])
    for (int j = 0; j < 3; j++) if (strncmp(KERNELS[j], x->v.s[0], strlen(x->v.s[0])) == 0) { kernel = j; hits++; }
  if (hits != 1) mi_input_error("kernel", NULL, "`kernel` must be \"gaussian\", \"adaptive\", or \"umap\".");
  int nn = neighbors(&e, 1, 15, &nn_auto);
  if (kernel == 0) {
    if (!is_word(eps, "bgh")) epsilon = arg(&e, "epsilon", "`epsilon` must be \"bgh\" or a positive number.", 0, 0, INFINITY);
    if (epsilon == 0) mi_input_error("epsilon", NULL, "`epsilon` must be \"bgh\" or a positive number.");
  }
  else if (mi_given(&e.f, "epsilon")) mi_input_error("epsilon", NULL, "`epsilon` is only used with kernel = \"gaussian\".");
  double alpha = arg(&e, "alpha", "`alpha` must be a number from 0 to 1.", 0, 0, 1), t = arg(&e, "t", "`t` must be a number of at least 0.", 0, 0, INFINITY);
  read_dm(&e);
  int n = e.n;
  if (e.k > n - 1) e.k = n - 1;
  nn   = fit_neighbors(&e, nn, nn_auto, 15);
  part = ints((size_t) n);

  if (n < 2) {
    for (int i = 0; i < n; i++) part[i] = i + 1;
    parts = n;
    nn    = 0;
  }
  else {
    apart(&e);
    size_t           N = (size_t) n, m1 = (size_t) nn + 1;
    umap_graph_t     g;
    diffmap_kernel_t kr;
    diffmap_eigen_t  r;
    if (kernel == 2) {
      umap_graph(e.d.dm, n, nn + 1, 1, 1, 1, e.f.cpus, ints(N * m1), doubles(N * m1), doubles(N), doubles(N), &g);
      kr.p = g.p; kr.j = g.j; kr.x = g.x;
    }
    else diffmap_kernel(e.d.dm, n, nn, kernel ? KERNEL_ADAPTIVE : KERNEL_GAUSSIAN, epsilon, e.f.cpus, kernel ? doubles(N) : NULL, &kr);
    if (kernel == 0) epsilon = kr.epsilon;
    for (int i = 0; i < kr.p[n]; i++) if (mi_isnan(kr.x[i]))
      mi_input_error("n_neighbors", NULL, "The adaptive kernel is undefined between linked samples whose median distance to their neighbors is 0 (duplicates); increase "
                     "`n_neighbors`, or use kernel = \"gaussian\".");
    diffmap_eigen(kr.p, kr.j, kr.x, n, alpha, e.k, e.f.cpus, part, &r);
    if (!r.converged) mi_warning("Diffusion map eigenvectors did not converge; coordinates may be inexact."); // # nocov
    parts = r.components;
    if (parts > 1)
      mi_warning("The neighbor graph has %d connected components; the first %d diffusion components only separate them. Increase `%s` to avoid this.",
                 parts, parts - 1 < e.k ? parts - 1 : e.k, kernel ? "n_neighbors" : "n_neighbors` or `epsilon");
    // ord_keep(): `n_axes` is how many were asked for, though fewer were found.
    char *keep = (char *) mi_alloc((size_t) r.k + 1, 1);
    eig = r.values;
    e.x = r.vectors;
    for (int j = 0; j < r.k; j++) m += keep[j] = eig[j] > (eig[0] > 0 ? SQRT_EPS * eig[0] : 0);
    if (m < e.k) mi_axes_warning(m, e.k);
    mi_keep_columns(e.x, n, keep, r.k);
    mi_keep_columns(eig, 1, keep, r.k);
    for (int j = 0; j < m; j++) {
      double by = pow(eig[j], t);
      for (int i = 0; i < n; i++) e.x[(size_t) j * N + (size_t) i] *= by;
    }
    mi_ord_flip(e.x, n, m);
  }
  e.k = m;
  mi_node *out = result(&e, "DC", eig, NULL);
  mi_set(out, "kernel",      mi_string(KERNELS[kernel]));
  mi_set(out, "epsilon",     mi_dbl(epsilon));
  mi_set(out, "alpha",       mi_dbl(alpha));
  mi_set(out, "t",           mi_dbl(t));
  mi_set(out, "n_neighbors", mi_int(nn));
  mi_set(out, "components",  mi_int(parts));
  mi_set(out, "membership",  membership(&e, part));
  return end(&e, out);
}


//======================================================
// isomap()
//======================================================
static const mi_arg_t ARGS_ISOMAP[] = {
  MI_ARG("dm"), MI_ARG_INT("n_axes", 3), MI_ARG_STR("n_neighbors", "auto"), MI_ARG_NULL("radius"), MI_ARG_NULL("data"), SPLIT_CPUS };

static mi_node *run_isomap (const mi_node *args) {

  embed_t e;
  int     nn = MI_NA_INT, nn_auto = 0, parts, *part, m = 0;
  double  radius = MI_NA_REAL, trace = 0, *eig = NULL, *prop = NULL;
  BEGIN(e, "isomap");
  const mi_node *x = mi_frame_value(&e.f, "radius");
  int            by_radius = x->type != MI_T_NULL;
  if (by_radius) {
    if (!mi_is_auto(mi_frame_value(&e.f, "n_neighbors"))) mi_input_error(NULL, NULL, "Give `n_neighbors` or `radius`, not both.");
    if (!mi_one_number(x, &radius) || radius < 0) mi_input_error("radius", NULL, "`radius` must be a number of at least 0, or NULL.");
  }
  else nn = neighbors(&e, 1, 5, &nn_auto);
  read_dm(&e);
  int n = e.n;
  if (e.k > n - 1) e.k = n - 1;
  if (!by_radius) nn = fit_neighbors(&e, nn, nn_auto, 5);
  part = ints((size_t) n);

  if (n < 2) {
    for (int i = 0; i < n; i++) part[i] = i + 1;
    parts = n;
    if (!by_radius) nn = 0;
  }
  else {
    // (Joining components: a table of closest pairs per thread, while all fit in 16
    // MB, and no more than 10 times the graph's own edges or 65,536.)
    double  *geo = doubles((size_t) e.d.n_dist);
    isomap_t iso;
    int      steps, ok;
    isomap_geodesics(e.d.dm, n, by_radius ? 0 : nn, radius, e.f.cpus, 16 * 1048576.0, 10, 65536, 0, geo, part, &iso);
    if (iso.max > 1e150)
      mi_input_error("dm", NULL, "`dm` is too large: its geodesic distances (sums of distances) exceed 1e150, too large to square; rescale `dm`.");
    parts = iso.components;
    if (parts > 1)
      mi_warning("The neighbor graph has %d connected components; they were joined at their closest samples. Increase `%s` to avoid this.", parts,
                 by_radius ? "radius" : "n_neighbors");
    eig   = doubles((size_t) e.k);
    e.x   = doubles((size_t) n * (size_t) e.k);
    trace = pcoa_axes(geo, n, e.k, e.f.cpus, e.x, eig, doubles((size_t) e.k), &steps, &ok);
    if (!ok) mi_warning("Isomap eigenvectors did not converge; coordinates may be inexact."); // # nocov
    char *keep = (char *) mi_alloc((size_t) e.k + 1, 1);
    m = mi_ord_keep(eig, e.k, keep);
    mi_keep_columns(e.x, n, keep, e.k);
    mi_keep_columns(eig, 1, keep, e.k);
    prop = doubles((size_t) m);
    for (int j = 0; j < m; j++) prop[j] = trace > 0 ? eig[j] / trace : eig[j];
  }
  e.k = m;
  mi_node *out = result(&e, "Isomap", eig, prop);
  mi_set(out, "trace",       mi_dbl(trace));
  mi_set(out, "n_neighbors", mi_int(nn));
  mi_set(out, "radius",      mi_dbl(radius));
  mi_set(out, "components",  mi_int(parts));
  mi_set(out, "membership",  membership(&e, part));
  return end(&e, out);
}


const mi_fn_t FNS_EMBED[] = {
  { "tsne",          run_tsne,      ARGS_TSNE },
  { "umap",          run_umap,      ARGS_UMAP },
  { "largevis",      run_largevis,  ARGS_LARGEVIS },
  { "pacmap",        run_pacmap,    ARGS_PACMAP },
  { "phate",         run_phate,     ARGS_PHATE },
  { "diffusion_map", run_diffusion, ARGS_DIFFUSION },
  { "isomap",        run_isomap,    ARGS_ISOMAP },
  { NULL, NULL, NULL }
};
