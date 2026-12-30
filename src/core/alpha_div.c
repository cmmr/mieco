// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The metrics from "scikit-bio ports" below (dominance, gini, goods_coverage,
// heip, hill, mcintosh_evenness, pielou, renyi, simpson_evenness, strong,
// tsallis) and chao1()'s bias correction are C ports of the formulas and
// edge-case branches of skbio.diversity.alpha (scikit-bio 0.7.4,
// skbio/diversity/alpha/_base.py, _gini.py and _chao1.py), and bwpd() is a
// modified C port of _phydiv() (skbio/diversity/alpha/_pd.py, scikit-bio
// 0.7.4: the unrooted branch set, counts below a branch < the sample's
// total, and the balance weights 2 min(f, 1 - f)^theta), restructured as a
// per-sample tree walk for mieco (see plans/phylo_hill.md), under this
// licence:
//
// Copyright (c) 2013--, scikit-bio development team.
// All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are
// met:
//
// * Redistributions of source code must retain the above copyright notice,
//   this list of conditions and the following disclaimer.
//
// * Redistributions in binary form must reproduce the above copyright
//   notice, this list of conditions and the following disclaimer in the
//   documentation and/or other materials provided with the distribution.
//
// * Neither the names scikit-bio, skbio, or biocore nor the names of its
//   contributors may be used to endorse or promote products derived from
//   this software without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
// IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO,
// THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
// PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR
// CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
// EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
// PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
// PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
// LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
// NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
// SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

#include "mieco_core.h"
#include "alpha_div.h"


static int     n_samples;
static int    *pos_vec;
static int    *otu_vec;
static double *val_vec;
static double *result_vec;
static int     n_otus;

/*
 * FOREACH_SAMPLE iterates over all samples, ensuring that each 
 * is assigned to only a single thread. Provides `sample`, `nnz`, 
 * and `result` initialized to 0; expects `result` at the end.
 */
#define FOREACH_SAMPLE(expression)                             \
  do {                                                         \
    int sample    = ((worker_t *)arg)->i;                      \
    int n_threads = ((worker_t *)arg)->n;                      \
                                                               \
    for (; sample < n_samples; sample += n_threads) {          \
      double *val_begin = val_vec + pos_vec[sample];           \
      double *val_end   = val_vec + pos_vec[sample + 1];       \
      int     nnz       = val_end - val_begin;                 \
      double result     = 0;                                   \
      if (nnz) {                                               \
        expression;                                            \
      }                                                        \
      else {                                                   \
        result = MI_NA_REAL;                                      \
      }                                                        \
      result_vec[sample] = result;                             \
    }                                                          \
  } while (0)

/*
 * FOREACH_VAL iterates over each value for the current sample.
 * Sets val to point to each value in val_vec in turn.
 */
#define FOREACH_VAL(expression)                                \
  do {                                                         \
    double *val = val_begin;                                   \
    for (; val != val_end; val++) {                            \
      expression;                                              \
    }                                                          \
  } while (0)



//======================================================
// Abundance-based Coverage Estimator (Chao & Lee 1992)
//======================================================

static int     ace_cutoff;           // The first count that is not rare.
static double *ace_rare_nnz_k_mtx;

static void *ace(void *arg) {
  
  int     thread_i       = ((worker_t *)arg)->i;
  int     cutoff         = ace_cutoff;
  double *rare_nnz_k_vec = ace_rare_nnz_k_mtx + (size_t) thread_i * (size_t) cutoff;
  
  FOREACH_SAMPLE(
    
    double abund_nnz = 0;
    double rare_sum  = 0;
    double rare_nnz  = 0;
    
    memset(rare_nnz_k_vec, 0, (size_t) cutoff * sizeof(double));
    
    // A count below 0, or one that is not a number, has no place among
    // the counts of counts: the sample's estimate is then NaN. (It used
    // to index before the array; and a count of 2^31 or more, which no
    // int holds, is compared as the double it is.)
    int bad = 0;

    FOREACH_VAL(
      double x = ceil(*val);
      if (!(x >= 0)) {
        bad = 1;
      }
      else if (x < cutoff) {
        int x_int = (int) x;
        rare_sum += x_int;
        rare_nnz++;
        rare_nnz_k_vec[x_int]++;
      }
      else {
        abund_nnz++;
      }
    ); // FOREACH_VAL
    
    for (int k = 1; k < cutoff; k++)
      result += (double) k * (k - 1) * rare_nnz_k_vec[k];
    
    double p = (1 - (rare_nnz_k_vec[1] / rare_sum));
    
    result = result * rare_nnz/(p * rare_sum * (rare_sum - 1)) - 1;
    if (result < 0) result = 0;
    result = abund_nnz + rare_nnz/p + result * rare_nnz_k_vec[1]/p;
    if (bad) result = NAN;
    
  ); // FOREACH_SAMPLE
  
  return NULL;
}

static pthread_func_t ace_setup(int n_threads, double param, int nnz) {
  
  // A cutoff above every count leaves them all rare, as one just above the
  // largest does: so the workspace is never larger than the data ask for,
  // and a cutoff of 2^31 - 1 is no overflow. (1 is in it always.)
  double most = 1;
  for (int k = 0; k < nnz; k++) {
    double x = ceil(val_vec[k]);
    if (x > most) most = x;   // (Not when x is NaN.)
  }
  double cutoff = fmin(param, most) + 1;
  if (cutoff > INT_MAX) cutoff = INT_MAX;
  
  ace_cutoff         = (int) cutoff;
  otu_vec            = maybe_free_one(otu_vec);
  ace_rare_nnz_k_mtx = safe_malloc((size_t) n_threads * (size_t) ace_cutoff * sizeof(double));
  
  return ace;
}
  
  
//======================================================
// Berger-Parker (Berger & Parker 1970)
// max(x) / sum(x)
//======================================================
static void *berger(void *arg) {
  FOREACH_SAMPLE(
    FOREACH_VAL(
      if (*val > result) result = *val;
    );
  );
  
  return NULL;
}
  
  
//======================================================
// Brillouin (Brillouin 1956)
// (log(sum(x)!) - sum(log(x!))) / sum(x)
// note: lgamma(x + 1) == log(x!). mi_lgammafn() keeps no state (C's lgamma()
// writes signgam, a data race across threads).
//======================================================
static void *brillouin(void *arg) {
  FOREACH_SAMPLE(
    
    double depth = 0;
  
    FOREACH_VAL(
      depth  += *val;
      result += mi_lgammafn(*val + 1);
    );
    
    result = (mi_lgammafn(depth + 1) - result) / depth;
  );
  
  return NULL;
}
  


//======================================================
// Chao1 (Chao 1984, 1987)
// bias-corrected: sum(x>0) + F1 * (F1 - 1) / (2 * (F2 + 1))
// classic:        sum(x>0) + F1^2 / (2 * F2), when F1 > 0 and F2 > 0
// As scikit-bio's chao1(), the classic form falls back on the
// bias-corrected one when there are no singletons or no doubletons.
//======================================================
static int chao1_bias_corrected;

static void *chao1(void *arg) {
  
  int bias_corrected = chao1_bias_corrected;
  
  FOREACH_SAMPLE(
    
    double ones = 0;
    double twos = 0;
    
    FOREACH_VAL(
      if      (*val == 1) ones++;
      else if (*val == 2) twos++;
    );
    
    if (!bias_corrected && ones && twos)
      result = nnz + (ones * ones) / (twos * 2);
    else
      result = nnz + ones * (ones - 1) / (2 * (twos + 1));
  );
  
  return NULL;
}

static pthread_func_t chao1_setup(double param) {
  chao1_bias_corrected = (int) param;
  return chao1;
}



//======================================================
// Faith's Phylogenetic Diversity
// Find the edges that an otu passes through.
//======================================================

static ecotree_t *faith_et;
static char      *faith_has_edge_mtx;

static void *faith(void *arg) {
  
  int     thread_i     = ((worker_t *)arg)->i;
  int     n_edges      = faith_et->n_edges;
  node_t *node_vec     = faith_et->node_vec;
  char   *has_edge_vec = faith_has_edge_mtx + (thread_i * n_edges);
  
  FOREACH_SAMPLE(
    
    memset(has_edge_vec, 0, n_edges * sizeof(char));
    
    int *otu_begin = otu_vec + pos_vec[sample];
    int *otu_end   = otu_vec + pos_vec[sample + 1];
    
    for (int *otu = otu_begin; otu != otu_end; otu++) {
      
      int node_i = *otu;    // start at OTU tip/leaf in tree
      while (node_i > -1) { // traverse until we hit the tree's root
        
        node_t *node   = node_vec + node_i;
        char *has_edge = has_edge_vec + node->edge;
        
        if (*has_edge) break; // already traversed
        *has_edge = 1;
        
        result += node->length;
        node_i  = node->parent;
      }
    }
    
  );
  
  return NULL;
}

static pthread_func_t faith_setup(int n_threads, ecotree_t *et) {
  
  faith_et           = et;
  faith_has_edge_mtx = safe_malloc((size_t) n_threads * (size_t) faith_et->n_edges * sizeof(char));
  
  return faith;
}


//======================================================
// Abundance-weighted phylogenetic metrics: hill_phylo
// (Chao, Chiu & Jost 2010), shannon_phylo (Allen et al.
// 2009) and bwpd (McCoy & Matsen 2013; scikit-bio's
// _phydiv(rooted = False), ported).
//
// For each sample, each branch b above a present tip gets
// c_b, the sum of the sample's values below it, and n_b,
// the number of present tips below it. a_b = c_b / N, and
// a_b = 1 exactly when n_b equals the sample's richness
// (the branches from the tips' common ancestor up to the
// root), so that the root path is recognised exactly for
// any input, integer or not.
//
// The branches are found by Faith's marking walk, which
// records them in first-visit order; their values then go
// up the tree child by child (Kahn's order: a node is
// passed up once all its touched children have been).
// Sums run over the branches in first-visit order, which
// depends only on the sample's features, so results are
// the same for any `cpus`; at q = 0 the order (and so the
// value) is exactly faith()'s.
//======================================================

static ecotree_t *pw_et;
static double     pw_param;   // q or theta
static double    *pw_cnt_mtx; // per thread: c_b, by node
static int       *pw_int_mtx; // per thread: n_b, pending, list, queue
static char      *pw_vis_mtx; // per thread: visited

#define PW_WALK                                                    \
  int     thread_i = ((worker_t *)arg)->i;                         \
  int     n_edges  = pw_et->n_edges;                               \
  node_t *node_vec = pw_et->node_vec;                              \
  double *cnt      = pw_cnt_mtx + (size_t)thread_i * n_edges;      \
  int    *ntip     = pw_int_mtx + (size_t)thread_i * n_edges * 4;  \
  int    *pending  = ntip    + n_edges;                            \
  int    *list     = pending + n_edges;                            \
  int    *queue    = list    + n_edges;                            \
  char   *vis      = pw_vis_mtx + (size_t)thread_i * n_edges;

// Fills cnt, ntip and list (m entries) for the current sample; N its total.
#define PW_BRANCHES                                                \
    int    *otu_begin = otu_vec + pos_vec[sample];                 \
    int     m = 0, tail = 0;                                       \
    double  N = 0;                                                 \
    for (int k = 0; k < nnz; k++) {                                \
      int v   = otu_begin[k];                                      \
      N      += val_begin[k];                                      \
      cnt[v]  = val_begin[k];                                      \
      ntip[v] = 1;                                                 \
      queue[tail++] = v;                                           \
      while (v > -1 && !vis[v]) {                                  \
        vis[v]    = 1;                                             \
        list[m++] = v;                                             \
        v = node_vec[v].parent;                                    \
        if (v > -1) pending[v]++;                                  \
      }                                                            \
    }                                                              \
    for (int head = 0; head < tail; head++) {                      \
      int v = queue[head];                                         \
      int p = node_vec[v].parent;                                  \
      if (p > -1) {                                                \
        cnt[p]  += cnt[v];                                         \
        ntip[p] += ntip[v];                                        \
        if (--pending[p] == 0) queue[tail++] = p;                  \
      }                                                            \
    }

// Clears the touched entries for the next sample.
#define PW_CLEAR                                                   \
    for (int i = 0; i < m; i++) {                                  \
      int v = list[i];                                             \
      cnt[v] = 0; ntip[v] = 0; pending[v] = 0; vis[v] = 0;         \
    }

#define PW_FRAC(v) (ntip[v] == nnz ? 1.0 : cnt[v] / N)


// qPD(Tbar) = Tbar * (sum_b (L_b / Tbar) a_b^q)^(1 / (1 - q)), with
// Tbar = sum_b L_b a_b; Tbar exp(H_p / Tbar) at q = 1; Tbar / max a_b
// (over L_b > 0) at q = Inf; sum_b L_b (Faith's PD) at q = 0.
static void *hill_phylo(void *arg) {
  PW_WALK
  double q = pw_param;
  FOREACH_SAMPLE(
    PW_BRANCHES
    if (q == 0) {
      for (int i = 0; i < m; i++) result += node_vec[list[i]].length;
    } else {
      double Tbar = 0;
      double s    = 0;
      for (int i = 0; i < m; i++) {
        int    v = list[i];
        double L = node_vec[v].length;
        double a = PW_FRAC(v);
        Tbar += L * a;
        if (q == 1)             { s -= L * a * log(a);           }
        else if (q == INFINITY) { if (L > 0 && a > s) s = a;     }
        else                    { s += L * pow(a, q);            }
      }
      if (mi_isnan(Tbar) || Tbar <= 0) result = MI_NA_REAL;
      else if (q == 1)              result = Tbar * exp(s / Tbar);
      else if (q == INFINITY)       result = Tbar / s;
      else                          result = Tbar * pow(s / Tbar, 1 / (1 - q));
    }
    PW_CLEAR
  );
  return NULL;
}

// H_p = -sum_b L_b a_b log(a_b)
static void *shannon_phylo(void *arg) {
  PW_WALK
  FOREACH_SAMPLE(
    PW_BRANCHES
    for (int i = 0; i < m; i++) {
      int    v = list[i];
      double a = PW_FRAC(v);
      result  -= node_vec[v].length * a * log(a);
    }
    PW_CLEAR
  );
  return NULL;
}

// BWPD_theta = sum_{b : 0 < c_b < N} L_b (2 min(a_b, 1 - a_b))^theta, with
// scikit-bio's arithmetic: no power at theta = 0 (presence) or theta = 1.
static void *bwpd(void *arg) {
  PW_WALK
  double theta = pw_param;
  FOREACH_SAMPLE(
    PW_BRANCHES
    for (int i = 0; i < m; i++) {
      int v = list[i];
      if (ntip[v] == nnz) continue; // root path: c_b = N
      double L = node_vec[v].length;
      if (theta == 0) {
        result += L;
      } else {
        double frac = cnt[v] / N;
        double bal  = 2 * fmin(frac, 1 - frac);
        if (theta < 1) bal = pow(bal, theta);
        result += L * bal;
      }
    }
    PW_CLEAR
  );
  return NULL;
}

static pthread_func_t pw_setup(int n_threads, ecotree_t *et, double param, pthread_func_t func) {
  
  pw_et       = et;
  pw_param    = param;
  size_t n    = (size_t)n_threads * pw_et->n_edges;
  pw_cnt_mtx  = safe_malloc(n * sizeof(double));
  pw_int_mtx  = safe_malloc(n * 4 * sizeof(int));
  pw_vis_mtx  = safe_malloc(n * sizeof(char));
  memset(pw_cnt_mtx, 0, n * sizeof(double));
  memset(pw_int_mtx, 0, n * 4 * sizeof(int));
  memset(pw_vis_mtx, 0, n * sizeof(char));
  
  return func;
}



//======================================================
// Fisher's diversity index (Fisher 1943)
// otus = fisher * log(1 + depth/fisher)
//======================================================
static int fisher_digits;

static void *fisher(void *arg) {
  
  int    digits = fisher_digits;
  double mult   = pow(10, digits);
  
  FOREACH_SAMPLE(
    
    double depth = 0;
    FOREACH_VAL(depth += *val);
    
    if (depth == nnz) {
      result = INFINITY;  // All singletons -> infinite loop
    }
    else {
      
      double alpha;
      double lo = 2;
      double hi = 16;
      
      // Sometimes the result will be less than 2 or greater than 16.
      while (lo * log(1 + depth/lo) > nnz) { hi = lo; lo /= 2; }
      while (hi * log(1 + depth/hi) < nnz) { lo = hi; hi *= 2; }
      
      // Check if range has converged to same value after rounding.
      while (round(hi * mult) != round(lo * mult)) {
        
        // This loop's guess for the alpha term.
        alpha = (lo + hi) / 2;
        
        // Update the range we need to examine.
        if (alpha * log(1 + depth/alpha) > nnz) { hi = alpha; }
        else                                    { lo = alpha; }
        
      }
      
      result = round(hi * mult) / mult;
    }
  );
  
  return NULL;
}

static pthread_func_t fisher_setup(double param) {
  fisher_digits = (int) param;
  return fisher;
}


//======================================================
// Inverse Simpson
// p <- x / sum(x)
// 1 / sum(p ** 2)
//======================================================
static void *inv_simpson(void *arg) {
  
  FOREACH_SAMPLE(
    
    FOREACH_VAL(result += *val * *val);
  
    result = 1 / result;
  );
  
  return NULL;
}


//======================================================
// Margalef (Margalef 1958)
// (sum(x > 0) - 1) / log(sum(x))
//======================================================
static void *margalef(void *arg) {
  
  FOREACH_SAMPLE(
    
    double depth = 0;
    
    FOREACH_VAL(depth += *val);
    
    result = (nnz - 1) / log(depth);
  );
  
  return NULL;
}


//======================================================
// McIntosh (McIntosh 1967)
// (sum(x) - sqrt(sum(x^2))) / (sum(x) - sqrt(sum(x)))
//======================================================
static void *mcintosh(void *arg) {
  
  FOREACH_SAMPLE(
    
    double depth = 0;
    
    FOREACH_VAL(
      depth  += *val;
      result += *val * *val;
    );
    
    result = (depth - sqrt(result)) / (depth - sqrt(depth));
  );
  
  return NULL;
}


//======================================================
// Menhinick (Menhinick 1964)
// sum(x > 0) / sqrt(sum(x))
//======================================================
static void *menhinick(void *arg) {
  
  FOREACH_SAMPLE(
    
    double depth = 0;
  
    FOREACH_VAL(depth += *val);
    
    result = nnz / sqrt(depth);
  );
  
  return NULL;
}


//======================================================
// Observed Features
// sum(x > 0)
//======================================================
static void *observed(void *arg) {
  
  FOREACH_SAMPLE(result = nnz);
  
  return NULL;
}


//======================================================
// Shannon (Shannon 1948)
// p <- x / sum(x)
// -sum(p * log(p))
//======================================================
static void *shannon(void *arg) {
  
  FOREACH_SAMPLE(
    
    FOREACH_VAL(result += *val * log(*val));
  
    result *= -1;
  );
  
  return NULL;
}


//======================================================
// Simpson (Simpson 1949)
// p <- x / sum(x)
// 1 - sum(p ** 2)
//======================================================
static void *simpson(void *arg) {
  
  FOREACH_SAMPLE(
    
    FOREACH_VAL(result += *val * *val);
  
    result = 1 - result;
  );
  
  return NULL;
}


//======================================================
// Squares Estimator (Alroy 2018)
// N = sum(x)      # sampling depth
// S = sum(x > 0)  # number of non-zero OTUs
// F1 = sum(x == 1) # singletons
// ((sum(x^2) * (F1^2)) / ((N^2) - F1 * S)) + S
//======================================================
static void *squares(void *arg) {
  
  FOREACH_SAMPLE(
    
    double depth      = 0;
    double singletons = 0;
    
    FOREACH_VAL(
      depth  += *val;
      result += *val * *val;
      if (*val == 1) singletons++;
    );
    
    double denominator = (depth * depth) - (singletons * nnz);
    
    if (denominator == 0) {
      result = INFINITY; // All singletons
    } else {
      result *= (singletons * singletons);
      result /= denominator;
      result += nnz;
    }
  );
  
  return NULL;
}




//======================================================
// scikit-bio ports (see the licence at the top of this file).
// Proportion-based metrics are called with norm = 'percent', so `val`
// holds p_i = x_i / sum(x); goods_coverage and mcintosh_evenness with
// norm = 'none', so `val` holds counts. strong and gini also take
// norm = 'none' and divide cumulative sums by the total, as scikit-bio.
//======================================================


// Simpson's Dominance: sum(p^2)
static void *dominance(void *arg) {
  FOREACH_SAMPLE(
    FOREACH_VAL(result += *val * *val);
  );
  return NULL;
}


// Good's Coverage (Good 1953): 1 - F1 / N
static void *goods(void *arg) {
  FOREACH_SAMPLE(
    double depth = 0;
    double ones  = 0;
    FOREACH_VAL(
      depth += *val;
      if (*val == 1) ones++;
    );
    result = 1 - ones / depth;
  );
  return NULL;
}


// Shannon entropy of the current sample's proportions.
#define SHANNON_H(H)                                           \
  double H = 0;                                                \
  FOREACH_VAL(H += -*val * log(*val));


// Heip's Evenness (Heip 1974): (exp(H) - 1) / (S - 1); 1 when S = 1
static void *heip(void *arg) {
  FOREACH_SAMPLE(
    if (nnz == 1) {
      result = 1;
    } else {
      SHANNON_H(H);
      result = (exp(H) - 1) / (nnz - 1);
    }
  );
  return NULL;
}


// Pielou's Evenness (Pielou 1966): H / log(S); 1 when S = 1
static void *pielou(void *arg) {
  FOREACH_SAMPLE(
    if (nnz == 1) {
      result = 1;
    } else {
      SHANNON_H(H);
      result = H / log(nnz);
    }
  );
  return NULL;
}


// Simpson's Evenness: 1 / (S * sum(p^2))
static void *simpson_e(void *arg) {
  FOREACH_SAMPLE(
    double D = 0;
    FOREACH_VAL(D += *val * *val);
    result = 1 / (nnz * D);
  );
  return NULL;
}


// McIntosh's Evenness (Heip & Engels 1974):
// sqrt(sum(x^2)) / sqrt((N - S + 1)^2 + S - 1)
static void *mcintosh_e(void *arg) {
  FOREACH_SAMPLE(
    double depth = 0;
    double sumsq = 0;
    FOREACH_VAL(
      depth += *val;
      sumsq += *val * *val;
    );
    double a = depth - nnz + 1;
    result = sqrt(sumsq) / sqrt(a * a + nnz - 1);
  );
  return NULL;
}


// Hill numbers, Renyi and Tsallis entropies of order q.
static double adiv_q;

// Hill (1973): sum(p^q)^(1/(1-q)); exp(H) at q = 1; 1/max(p) at q = Inf
static void *hill(void *arg) {
  double q = adiv_q;
  FOREACH_SAMPLE(
    if (q == 1) {
      SHANNON_H(H);
      result = exp(H);
    } else if (q == INFINITY) {
      FOREACH_VAL(if (*val > result) result = *val);
      result = 1 / result;
    } else {
      FOREACH_VAL(result += pow(*val, q));
      result = pow(result, 1 / (1 - q));
    }
  );
  return NULL;
}

// Renyi (1961): log(sum(p^q)) / (1 - q); log(S) at 0, H at 1,
// -log(max(p)) at Inf; 0 when S = 1
static void *renyi(void *arg) {
  double q = adiv_q;
  FOREACH_SAMPLE(
    if (nnz == 1) {
      result = 0;
    } else if (q == 0) {
      result = log(nnz);
    } else if (q == 1) {
      SHANNON_H(H);
      result = H;
    } else if (q == INFINITY) {
      FOREACH_VAL(if (*val > result) result = *val);
      result = -log(result);
    } else {
      FOREACH_VAL(result += pow(*val, q));
      result = log(result) / (1 - q);
    }
  );
  return NULL;
}

// Tsallis (1988): (1 - sum(p^q)) / (q - 1); H at 1, 0 at Inf; 0 when S = 1
static void *tsallis(void *arg) {
  double q = adiv_q;
  FOREACH_SAMPLE(
    if (nnz == 1 || q == INFINITY) {
      result = 0;
    } else if (q == 1) {
      SHANNON_H(H);
      result = H;
    } else {
      FOREACH_VAL(result += pow(*val, q));
      result = (1 - result) / (q - 1);
    }
  );
  return NULL;
}

static pthread_func_t q_setup(double param, pthread_func_t func) {
  adiv_q = param;
  return func;
}


// Strong's Dominance and the Gini index sort each sample's values into a
// buffer of their own thread's.
static double *sort_buf_mtx;
static int     sort_buf_len;

static int cmp_increasing(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

static int cmp_decreasing(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  return (x < y) - (x > y);
}

// Strong (2002): max_i(c_i / N - i / S), c_i the cumulative sums of the
// values sorted in decreasing order.
static void *strong(void *arg) {
  
  double *buf = sort_buf_mtx + (size_t)((worker_t *)arg)->i * sort_buf_len;
  
  FOREACH_SAMPLE(
    
    double depth = 0;
    FOREACH_VAL(depth += *val);
    
    memcpy(buf, val_begin, nnz * sizeof(double));
    qsort(buf, nnz, sizeof(double), cmp_decreasing);
    
    double cumsum = 0;
    result = (-INFINITY);
    for (int i = 0; i < nnz; i++) {
      cumsum  += buf[i];
      double d = cumsum / depth - (double)(i + 1) / nnz;
      if (d > result) result = d;
    }
  );
  
  return NULL;
}

// Gini index, by rectangles: max(0, 1 - 2B), B = mean(L_j) over all K
// features of the table, L the Lorenz curve (cumulative shares of the
// values sorted increasing). Absent features sort first and add nothing.
static void *gini(void *arg) {
  
  double *buf = sort_buf_mtx + (size_t)((worker_t *)arg)->i * sort_buf_len;
  double  dx  = 1 / (double)n_otus;
  
  FOREACH_SAMPLE(
    
    double depth = 0;
    FOREACH_VAL(depth += *val);
    
    memcpy(buf, val_begin, nnz * sizeof(double));
    qsort(buf, nnz, sizeof(double), cmp_increasing);
    
    double cumsum = 0;
    double B      = 0;
    for (int i = 0; i < nnz; i++) {
      cumsum += buf[i];
      B      += cumsum / depth;
    }
    B     *= dx;
    result = 1 - 2 * B;
    if (result < 0) result = 0;
  );
  
  return NULL;
}

static pthread_func_t sort_setup(int n_threads, pthread_func_t func) {
  
  sort_buf_len = 1;
  for (int i = 0; i < n_samples; i++) {
    int nnz = pos_vec[i + 1] - pos_vec[i];
    if (nnz > sort_buf_len) sort_buf_len = nnz;
  }
  
  sort_buf_mtx = safe_malloc((size_t)n_threads * sort_buf_len * sizeof(double));
  
  return func;
}



//======================================================
// The kernel. Distributes work across threads. `out`: one
// value per sample of `em`, which is first normalized by
// `norm`, unless that is 0.
//
// param: ACE's cutoff, Chao1's `bias_corrected` (0 or 1),
//        Fisher's digits, q or theta; not read by others.
// et:    the tree, for Faith's PD and the abundance-
//        weighted phylogenetic metrics; else not read.
//
// Its memory is safe_malloc()'s: the caller's free_all()
// frees it, `em` and `et`.
//======================================================
void alpha_div(
    int algorithm, ecomatrix_t *em, int norm, int n_threads, double param,
    ecotree_t *et, double *out ) {
  
  const unsigned char *missing = mi_missing(em);
  if (norm) normalize(em, norm, n_threads, 0, NULL);
  
  n_samples = em->n_samples;
  pos_vec   = em->pos_vec;
  otu_vec   = em->otu_vec;
  val_vec   = em->val_vec;
  n_otus    = em->n_otus;
  
  
  // function to run
  // void * (*adiv_func)(void *) = NULL;
  pthread_func_t adiv_func = NULL;
  switch (algorithm) {
    case ADIV_ACE:         adiv_func = ace_setup(n_threads, param, em->nnz); break;
    case ADIV_BERGER:      adiv_func = berger;                 break;
    case ADIV_BRILLOUIN:   adiv_func = brillouin;              break;
    case ADIV_CHAO1:       adiv_func = chao1_setup(param);     break;
    case ADIV_FAITH:       adiv_func = faith_setup(n_threads, et); break;
    case ADIV_FISHER:      adiv_func = fisher_setup(param);    break;
    case ADIV_INV_SIMPSON: adiv_func = inv_simpson;            break;
    case ADIV_MARGALEF:    adiv_func = margalef;               break;
    case ADIV_MCINTOSH:    adiv_func = mcintosh;               break;
    case ADIV_MENHINICK:   adiv_func = menhinick;              break;
    case ADIV_OBSERVED:    adiv_func = observed;               break;
    case ADIV_SHANNON:     adiv_func = shannon;                break;
    case ADIV_SIMPSON:     adiv_func = simpson;                break;
    case ADIV_SQUARES:     adiv_func = squares;                break;
    case ADIV_DOMINANCE:   adiv_func = dominance;              break;
    case ADIV_GINI:        adiv_func = sort_setup(n_threads, gini);   break;
    case ADIV_GOODS:       adiv_func = goods;                  break;
    case ADIV_HEIP:        adiv_func = heip;                   break;
    case ADIV_HILL:        adiv_func = q_setup(param, hill);   break;
    case ADIV_MCINTOSH_E:  adiv_func = mcintosh_e;             break;
    case ADIV_PIELOU:      adiv_func = pielou;                 break;
    case ADIV_RENYI:       adiv_func = q_setup(param, renyi);  break;
    case ADIV_SIMPSON_E:   adiv_func = simpson_e;              break;
    case ADIV_STRONG:      adiv_func = sort_setup(n_threads, strong); break;
    case ADIV_TSALLIS:     adiv_func = q_setup(param, tsallis); break;
    case ADIV_HILL_PHYLO:  adiv_func = pw_setup(n_threads, et, param, hill_phylo);    break;
    case ADIV_SHANNON_PHYLO: adiv_func = pw_setup(n_threads, et, param, shannon_phylo); break;
    case ADIV_BWPD:        adiv_func = pw_setup(n_threads, et, param, bwpd);          break;
  }
  
  if (adiv_func == NULL) { // # nocov start
    mi_error("Invalid alpha diversity algorithm.");
  } // # nocov end
  
  
  result_vec = out;
  
  run_parallel(adiv_func, n_threads, n_samples);
  mi_missing_samples(out, n_samples, missing);
}
