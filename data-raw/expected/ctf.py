#!/usr/bin/env python3
# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
"""
Reference results for mieco::ctf(), from gemelli 0.0.13.

Writes the text fixtures data-raw/expected/ctf/<name>.txt, which
data-raw/expected/ctf.r converts into tests/full/expected/ctf.rds for
tests/full/{build,validation}/test-ctf.r. There is no Python where the
package is developed, so the committed text files are the reference; this
script is only re-run to regenerate them.

Usage (from the package root):

    python -I data-raw/expected/ctf.py <gemelli-0.0.13 source dir> \
        data-raw/expected/ctf

Needs numpy, scipy, pandas (before 3.0: gemelli writes into arrays that
pandas 3 makes read-only), scikit-bio and biom-format. gemelli's
preprocessing module also imports `t2t` and `bp`, which are only used for
phylogenetic methods; they are stubbed out here if not installed. gemelli
itself is imported from its source directory and is not modified.

Each case runs gemelli.ctf.ctf() on a simulated longitudinal table (subjects
in two groups, some samples missing; no ties in the subjects' or states'
total counts, whose order gemelli sorts by with an unstable sort), and
records:

  * the counts (samples S<i> x features F<j>), each sample's subject and
    state, and the arguments;
  * gemelli's orders: subjects, features, states;
  * the robust tensor power method's eigenvalues and factors
    (robust_tensor_power_method(), components in the order found);
  * the factorization: tenals()'s eigenvalues (decreasing) and factors
    (whose columns gemelli puts in increasing order of eigenvalue), rows in
    gemelli's orders, and its relative error;
  * gemelli's outputs as they are: the subject biplot (samples, features,
    eigvals, proportion_explained), the state loadings, the subject and
    feature trajectories, and the distance matrix;
  * the subject biplot with mieco's corrections (rows kept in place, each
    component's eigenvalue paired with its own factors): u, s and v of the
    double-centred A diag(lambda) B', rows in gemelli's orders.

In two cases gemelli is given the table that mieco makes of the recorded
one, because gemelli itself mishandles it: `repeats` has two samples for
some (subject, state) pairs, and gemelli gets their mean counts; `cut` has
samples below min_sample_count (which make gemelli fail), and gemelli gets
the table and metadata without them.

The file mt19937.txt holds the first 1,000 values of numpy's
RandomState(42).random_sample().
"""

import sys
import types
import warnings

import numpy as np
import pandas as pd

import skbio  # noqa: F401
import biom

for name in ['t2t', 't2t.nlevel', 'bp']:
    try:
        __import__(name)
    except ImportError:
        sys.modules[name] = types.ModuleType(name)
if not hasattr(sys.modules['t2t'], 'nlevel'):
    sys.modules['t2t'].nlevel = sys.modules['t2t.nlevel']
for attr in ['parse_newick', 'to_skbio_treenode']:
    if not hasattr(sys.modules['bp'], attr):
        setattr(sys.modules['bp'], attr, None)

sys.path.insert(0, sys.argv[1])

import gemelli  # noqa: E402
from gemelli.ctf import ctf  # noqa: E402
from gemelli.preprocessing import build  # noqa: E402
from gemelli.factorization import (tenals,  # noqa: E402
                                   robust_tensor_power_method)
from gemelli.rpca import rpca_table_processing  # noqa: E402

assert gemelli.__version__ == '0.0.13', gemelli.__version__

OUT = sys.argv[2]


# ----------------------------------------------------------------------
# Output
# ----------------------------------------------------------------------

def fmt(x):
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    if np.isnan(x):
        return 'NaN'
    return '%.17g' % x


def block(f, name, x):
    """A block: '@ name nrow ncol', then one line per row."""
    x = np.atleast_2d(np.asarray(x, dtype=float))
    f.write('@ %s %d %d\n' % (name, x.shape[0], x.shape[1]))
    for row in x:
        f.write(' '.join(fmt(v) for v in row) + '\n')


def labels(f, name, x):
    """Labels: '$ name', then one line of space-separated labels."""
    f.write('$ %s\n' % name)
    f.write(' '.join(str(v) for v in x) + '\n')


# ----------------------------------------------------------------------
# Data
# ----------------------------------------------------------------------

def simulate(rng, n_subj, states, p, drop, depth, dropout):
    """Counts of n_subj subjects (two groups) at each state, with `drop`
    samples missing. Returns (counts: DataFrame samples x features,
    metadata)."""
    base = rng.normal(0, 1.5, p)
    grp = np.arange(n_subj) % 2
    eff = rng.normal(0, 1.0, p) * (rng.random(p) < 0.3)
    trend = rng.normal(0, 0.4, p) * (rng.random(p) < 0.3)
    rows, meta = [], []
    for s in range(n_subj):
        subj_eff = rng.normal(0, 0.5, p)
        for t, st in enumerate(states):
            logit = base + grp[s] * eff + t * trend * (1 + grp[s]) + subj_eff \
                + rng.normal(0, 0.3, p)
            prob = np.exp(logit - logit.max())
            prob /= prob.sum()
            d = depth * np.exp(rng.normal(0, 0.4))
            x = rng.poisson(d * prob) * (rng.random(p) >= dropout)
            rows.append(x)
            meta.append(('P%d' % (s + 1), st))
    counts = np.array(rows, dtype=np.int64)
    keep = np.ones(len(rows), bool)
    keep[rng.choice(len(rows), drop, replace=False)] = False
    ids = ['S%d' % (i + 1) for i in range(len(rows))]
    df = pd.DataFrame(counts, index=ids, columns=['F%d' % (j + 1) for j in range(p)])
    md = pd.DataFrame(meta, index=ids, columns=['subject', 'state'])
    return df[keep], md[keep]


def acceptable(df, md, mfc, mff, msc):
    """No ties in subjects' and states' total counts (after filtering);
    every sample with two non-zero counts; no robust clr value exactly 0;
    no sample removed by the filters (gemelli then fails)."""
    bt = biom.Table(df.values.T, list(df.columns), list(df.index))
    ft = rpca_table_processing(bt, msc, mfc, mff)
    if len(ft.ids()) != len(df.index):
        return False
    x = pd.DataFrame(ft.matrix_data.toarray().T, ft.ids(), ft.ids('observation'))
    if ((x > 0).sum(1) < 2).any():
        return False
    lx = np.log(x.where(x > 0))
    r = lx.sub(lx.mean(1), axis=0)
    if (r == 0).any().any():
        return False
    dep = x.sum(1)
    for col in ['subject', 'state']:
        tot = dep.groupby(md[col]).sum()
        if tot.duplicated().any():
            return False
    return True


# ----------------------------------------------------------------------
# A case
# ----------------------------------------------------------------------

def run(name, seed, n_subj, states, p, drop, depth, dropout,
        k=3, als=25, rtpm=25, n_init=25, msc=0, mfc=0, mff=0,
        repeats=0, cut=0):
    rng = np.random.default_rng(seed)
    while True:
        df, md = simulate(rng, n_subj, states, p, drop, depth, dropout)
        full, full_md = df, md
        if repeats:
            # A second sample for `repeats` of them; gemelli gets the means.
            rep = [df.index[i] for i in
                   sorted(rng.choice(len(df.index), repeats, replace=False))]
            x2 = pd.DataFrame(rng.poisson(df.loc[rep].values * 1.6 + 0.3),
                              index=[i + 'b' for i in rep], columns=df.columns)
            m2 = md.loc[rep].copy()
            m2.index = x2.index
            full, full_md = pd.concat([df, x2]), pd.concat([md, m2])
            df = df.astype(float)
            df.loc[rep] = (df.loc[rep].values + x2.values) / 2
        if cut:
            # min_sample_count removes the `cut` smallest samples; gemelli
            # gets the table and metadata without them.
            tot = df.sum(1).sort_values()
            if tot.iloc[cut - 1] == tot.iloc[cut]:
                continue
            cut_msc = int(tot.iloc[cut - 1])
            df, md = df[df.sum(1) > cut_msc], md[df.sum(1) > cut_msc]
        if acceptable(df, md, mfc, mff, msc):
            break

    bt = biom.Table(df.values.T, list(df.columns), list(df.index))
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        ord_res, state_ordn, dists, straj, ftraj = ctf(
            bt, md.copy(), 'subject', 'state', n_components=k,
            min_sample_count=msc, min_feature_count=mfc,
            min_feature_frequency=mff, max_iterations_als=als,
            max_iterations_rptm=rtpm, n_initializations=n_init)

    # The tensor, as ctf_helper() builds it, and its factorization.
    ft = rpca_table_processing(
        biom.Table(df.values.T, list(df.columns), list(df.index)), msc, mfc, mff)
    tab = pd.DataFrame(ft.matrix_data.toarray(), ft.ids('observation'), ft.ids())
    tens = build()
    tens.construct(tab, md[['state', 'subject']].copy(), 'subject', ['state'])
    T = tens.rclr_transformed
    mask = np.zeros(T.shape)
    mask[abs(T) > 0] = 1
    ev0, L0 = robust_tensor_power_method(T, k, n_init, rtpm, 1e-5)
    loads, s, err = tenals(T, mask, n_components=k, n_initializations=n_init,
                           max_als_iterations=als, max_rtpm_iterations=rtpm,
                           tol_als=1e-7, tol_rtpm=1e-5, fillna=1.0)
    lam = np.diag(s)

    # mieco's corrections: rows in place, eigenvalues paired with their
    # own factors (loads' columns are in increasing order of eigenvalue).
    A = loads[0] - loads[0].mean(0)
    B = loads[1] - loads[1].mean(0)
    X = A @ np.diag(lam[::-1]) @ B.T
    X = X - X.mean(axis=0)
    X = X - X.mean(axis=1).reshape(-1, 1)
    u, sv, vt = np.linalg.svd(X, full_matrices=False)
    r = min(min(X.shape), k)

    with open('%s/%s.txt' % (OUT, name), 'w') as f:
        f.write('# gemelli 0.0.13 ctf(): case %s\n' % name)
        block(f, 'args', [[k, als, rtpm, n_init, cut_msc if cut else msc,
                           mfc, mff]])
        labels(f, 'sample_ids', full.index)
        labels(f, 'feature_ids', full.columns)
        labels(f, 'sample_subject', full_md['subject'])
        block(f, 'sample_state', [full_md['state'].values])
        block(f, 'counts', full.values)
        labels(f, 'subject_order', tens.subject_order)
        labels(f, 'feature_order', tens.feature_order)
        block(f, 'state_order', [tens.condition_orders[0]])
        block(f, 'rtpm_lambda', [ev0.ravel()])
        for m, nm in enumerate(['A', 'B', 'C']):
            block(f, 'rtpm_' + nm, L0[m])
        block(f, 'lambda', [lam])
        for m, nm in enumerate(['A', 'B', 'C']):
            block(f, nm, loads[m])
        block(f, 'error', [[err]])
        # gemelli's outputs as they are.
        labels(f, 'gem_subjects', ord_res.samples.index)
        block(f, 'gem_samples', ord_res.samples.values)
        labels(f, 'gem_features', ord_res.features.index)
        block(f, 'gem_features', ord_res.features.values)
        block(f, 'gem_eigvals', [ord_res.eigvals.values])
        block(f, 'gem_prop', [ord_res.proportion_explained.values])
        block(f, 'gem_states', [state_ordn.samples.index.values])
        block(f, 'gem_state_loadings', state_ordn.samples.values)
        pcs = [c for c in straj.columns if c.startswith('PC')]
        labels(f, 'gem_traj_ids', straj.index)
        block(f, 'gem_traj', straj[pcs].values)
        pcs = [c for c in ftraj.columns if c.startswith('PC')]
        labels(f, 'gem_ftraj_features', ftraj['feature_id'])
        block(f, 'gem_ftraj_states', [ftraj['state'].values])
        block(f, 'gem_ftraj', ftraj[pcs].values)
        labels(f, 'gem_dist_ids', dists.ids)
        block(f, 'gem_dist', dists.data)
        # The corrected biplot.
        block(f, 'fix_u', u[:, :r])
        block(f, 'fix_s', [sv[:r]])
        block(f, 'fix_v', vt[:r].T)
    print(name, 'done: lambda', lam, 'error', err)


run('basic', 1, 8, [0, 7, 14, 28], 50, 3, 2000, 0.2)
run('filter', 2, 8, [1, 2, 3], 60, 2, 3000, 0.3, mfc=30, mff=20)
run('rank2', 3, 10, [0, 1, 2, 3, 4], 40, 6, 1500, 0.25, k=2)
run('options', 4, 12, [5, 10, 15], 80, 4, 2500, 0.2, k=4, als=7, rtpm=10, n_init=6)
run('large', 5, 24, [0, 2, 4, 6, 8], 100, 12, 4000, 0.3, k=3)
run('repeats', 6, 8, [0, 1, 2], 40, 2, 2000, 0.25, repeats=4)
run('cut', 7, 9, [0, 1, 2, 3], 40, 2, 2000, 0.25, cut=2)

with open('%s/mt19937.txt' % OUT, 'w') as f:
    f.write('# numpy RandomState(42).random_sample(1000)\n')
    block(f, 'mt', [np.random.RandomState(42).random_sample(1000)])
