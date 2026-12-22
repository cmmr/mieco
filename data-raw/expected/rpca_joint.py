#!/usr/bin/env python3
# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
"""
Reference results for mieco::rpca_joint(), from gemelli 0.0.13.

Writes the text fixtures data-raw/expected/rpca_joint/<name>.txt, which
data-raw/expected/rpca_joint.r converts into
tests/full/expected/rpca_joint.rds for
tests/full/{build,validation}/test-rpca_joint.r. There is no Python where
the package is developed, so the committed text files are the reference;
this script is only re-run to regenerate them.

Usage (from the package root):

    python -I data-raw/expected/rpca_joint.py <gemelli-0.0.13 source dir> \
        data-raw/expected/rpca_joint

Needs numpy, scipy, pandas (before 3.0: gemelli writes into arrays that
pandas 3 makes read-only), scikit-bio and biom-format. gemelli's
preprocessing module also imports `t2t` and `bp`, which are only used for
phylogenetic RPCA; they are stubbed out here if not installed. gemelli
itself is imported from its source directory and is not modified.

Each case runs gemelli.rpca.joint_rpca() (or rpca_with_cv() for one
table) on tables whose samples partly overlap, with an explicit train/test
column (gemelli's own choice of test samples orders its training samples
by a Python set, which changes from run to run), and records:

  * the tables (features named T<t>F<j>, samples S<i>), k, the test
    samples, and the filters;
  * the result: the samples' rows of gemelli's ordination (training
    samples' u, then the projected test samples), the features' loadings,
    the singular values ("eigvals"), proportion_explained, the CV table's
    mean and std, and the distances;
  * the initial factors: svds()'s U and V of the stacked training tables
    scaled as OptSpace scales them (smallest singular value first), and the
    first S, with the training samples' order;
  * for the "auto" case, gemelli's own choice of test samples (no train/test
    column), and the order of the first table's samples along the first
    axis of its rpca, from which it chooses them.

svds() is called with a fixed seed (gemelli.optspace.svds is replaced by a
wrapper passing rng = numpy.random.default_rng(SEED)), so that the
fixtures are reproducible; the start only changes results at the level of
ARPACK's tolerance.
"""

import sys
import types
import warnings

import numpy as np
import pandas as pd

import skbio  # noqa: F401
import skbio.diversity._util  # noqa: F401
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
import gemelli.optspace as optspace  # noqa: E402
import gemelli.rpca as grpca  # noqa: E402
from gemelli.preprocessing import matrix_rclr  # noqa: E402

assert gemelli.__version__ == '0.0.13', gemelli.__version__

OUT = sys.argv[2]
SEED = 20261221

_svds = optspace.svds


def seeded_svds(obs, k, which='LM'):
    return _svds(obs, k, which=which, rng=np.random.default_rng(SEED))


optspace.svds = seeded_svds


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


def sid(s):
    return int(s[1:])


def fid(f):
    t, j = f[1:].split('F')
    return int(t), int(j)


# ----------------------------------------------------------------------
# Tables
# ----------------------------------------------------------------------

def joint_tables(rng, n, ps, groups, sd_group, sd_noise, depth, dropout):
    """Tables of the same n samples, in `groups` groups that differ in
    every table."""
    g = np.arange(n) % groups
    out = []
    for p in ps:
        base = rng.normal(0, 1.5, p)
        mu = base + rng.normal(0, sd_group, (groups, p))
        rows = []
        for i in range(n):
            logit = mu[g[i]] + rng.normal(0, sd_noise, p)
            prob = np.exp(logit - logit.max())
            prob /= prob.sum()
            d = depth * np.exp(rng.normal(0, 0.5))
            x = rng.poisson(d * prob)
            x = x * (rng.random(p) >= dropout)
            rows.append(x)
        out.append(np.array(rows, dtype=np.int64))
    return out


def clean(counts):
    """True if gemelli's missing values are exactly the zero counts, and
    every sample has two non-zero counts."""
    with np.errstate(divide='ignore', invalid='ignore'):
        r = matrix_rclr(counts.astype(float))
    observed = np.isfinite(r) & (r != 0)
    return (np.all(observed == (counts > 0)) and
            np.all((counts > 0).sum(axis=1) >= 2) and
            np.all((counts > 0).sum(axis=0) >= 1))


# ----------------------------------------------------------------------
# gemelli runs
# ----------------------------------------------------------------------

def to_biom(counts, t, samples, pre=False):
    p = counts.shape[1]
    fids = ['T%dF%d' % (t, j + 1) for j in range(p)]
    x = counts.astype(float)
    if pre:
        # Already transformed: the robust clr, NaN where the count is 0.
        with np.errstate(divide='ignore', invalid='ignore'):
            x = matrix_rclr(x)
    return biom.Table(x.T, fids, samples)


def run(case):
    rng = np.random.default_rng(case['seed'])
    while True:
        tabs = joint_tables(rng, case['n'], case['ps'], 3, 1.5, 0.5,
                            case['depth'], case['dropout'])
        if all(clean(x) for x in tabs):
            break
    # Samples: table t has S(1 + shift_t) .. S(n + shift_t), so that only
    # some samples are in every table.
    names = []
    for t, x in enumerate(tabs):
        sh = case['shift'][t]
        names.append(['S%d' % (i + 1 + sh) for i in range(x.shape[0])])
    pre = case.get('pre', False)
    bt = [to_biom(x, t + 1, nm, pre)
          for t, (x, nm) in enumerate(zip(tabs, names))]
    shared = sorted(set.intersection(*[set(nm) for nm in names]), key=sid)
    test = [s for s in shared if sid(s) % case['every'] == 0]
    md = pd.DataFrame(
        {'tt': ['test' if s in test else 'train' for s in shared]},
        index=shared)

    rec = dict(svds=[], sv=[])
    real_svds = optspace.svds
    real_sv = optspace.singular_values

    def svds(obs, k, which='LM'):
        res = real_svds(obs, k, which=which)
        rec['svds'].append(res)
        return res

    def singular_values(U, V, obs, mask):
        S = real_sv(U, V, obs, mask)
        rec['sv'].append(S.copy())
        return S

    optspace.svds = svds
    optspace.singular_values = singular_values
    real_joint = optspace.OptSpace.joint_solve
    order = {}

    def joint_solve(self, multiple_obs):
        order['n'] = multiple_obs[0][1].shape[0]
        return real_joint(self, multiple_obs)

    optspace.OptSpace.joint_solve = joint_solve
    real_helper = grpca.joint_optspace_helper

    def helper(tables, n_components, max_iterations, test_samples,
               train_samples):
        order['train'] = [sid(s) for s in train_samples]
        return real_helper(tables, n_components, max_iterations,
                           test_samples, train_samples)

    grpca.joint_optspace_helper = helper
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            kw = dict(n_test_samples=len(test), sample_metadata=md,
                      train_test_column='tt', n_components=case['k'],
                      max_iterations=case['iters'],
                      min_sample_count=case['filters'][0],
                      min_feature_count=case['filters'][1],
                      min_feature_frequency=case['filters'][2])
            if len(bt) == 1:
                ord_res, dist_res, cv = grpca.rpca_with_cv(bt[0], **kw)
            else:
                ord_res, dist_res, cv = grpca.joint_rpca(
                    bt, rclr_transform_tables=not pre, **kw)
    finally:
        optspace.svds = real_svds
        optspace.singular_values = real_sv
        optspace.OptSpace.joint_solve = real_joint
        grpca.joint_optspace_helper = real_helper

    n_train = order['n']
    U0, s0, Vt0 = rec['svds'][0]
    m = Vt0.shape[1]
    u0 = U0 * np.sqrt(n_train)
    v0 = (Vt0 * np.sqrt(m)).T

    k = case['k']
    smp = ord_res.samples.iloc[:, :k]
    fea = ord_res.features.iloc[:, :k]
    dist = dist_res.filter(smp.index).data

    out = dict(
        e2e_samples=np.array([sid(s) for s in smp.index]),
        e2e_features=np.array([fid(f) for f in fea.index]),
        e2e_u=smp.values, e2e_v=fea.values,
        e2e_eig=ord_res.eigvals.values[:k],
        e2e_prop=ord_res.proportion_explained.values[:k],
        e2e_cv=cv[['mean_CV', 'std_CV']].values,
        e2e_dist=dist[np.triu_indices(len(smp.index), 1)],
        train=np.array(order['train']), u0=u0, v0=v0, s0=rec['sv'][0],
        sv0=s0)
    return tabs, names, test, out


def run_auto(tabs, names, k):
    """gemelli's own choice of test samples, and the first table's samples
    sorted along the first axis of its rpca."""
    bt = [to_biom(x, t + 1, nm) for t, (x, nm) in enumerate(zip(tabs, names))]
    seen = {}
    real_helper = grpca.joint_optspace_helper

    def helper(tables, n_components, max_iterations, test_samples,
               train_samples):
        seen['test'] = [sid(s) for s in test_samples]
        return real_helper(tables, n_components, max_iterations,
                           test_samples, train_samples)

    real_opt = grpca.optspace_helper

    def opt_helper(*a, **kw):
        res = real_opt(*a, **kw)
        pc1 = res[0].samples.iloc[:, 0]
        seen['pc1'] = pc1.values.copy()
        seen['pc1_samples'] = [sid(s) for s in pc1.index]
        return res

    grpca.joint_optspace_helper = helper
    grpca.optspace_helper = opt_helper
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            grpca.joint_rpca(bt, n_test_samples=5, n_components=k)
    finally:
        grpca.joint_optspace_helper = real_helper
        grpca.optspace_helper = real_opt
    return seen


CASES = [
    dict(name='two', seed=1, n=30, ps=[25, 18], shift=[0, 3], every=5,
         k=3, iters=5, depth=3000, dropout=0.2, filters=(0, 0, 0)),
    dict(name='three', seed=2, n=28, ps=[20, 30, 12], shift=[0, 2, 1],
         every=4, k=2, iters=7, depth=5000, dropout=0.3, filters=(0, 0, 0)),
    dict(name='one', seed=3, n=25, ps=[22], shift=[0], every=6, k=3,
         iters=5, depth=2000, dropout=0.25, filters=(0, 0, 0)),
    dict(name='filter', seed=4, n=30, ps=[30, 20], shift=[0, 2], every=7,
         k=3, iters=4, depth=1500, dropout=0.3, filters=(500, 20, 30)),
    dict(name='none', seed=5, n=26, ps=[16, 21], shift=[1, 0], every=5,
         k=3, iters=6, depth=4000, dropout=0.25, filters=(0, 0, 0),
         pre=True),
]


def main():
    for case in CASES:
        tabs, names, test, out = run(case)
        path = '%s/%s.txt' % (OUT, case['name'])
        with open(path, 'w') as f:
            f.write('# gemelli %s joint_rpca() reference for mieco; '
                    'generated by data-raw/expected/rpca_joint.py\n'
                    % gemelli.__version__)
            block(f, 'n_tables', [len(tabs)])
            for t, (x, nm) in enumerate(zip(tabs, names)):
                block(f, 'counts%d' % (t + 1), x)
                block(f, 'samples%d' % (t + 1), [[sid(s) for s in nm]])
            block(f, 'k', [case['k']])
            block(f, 'iters', [case['iters']])
            block(f, 'filters', [list(case['filters'])])
            block(f, 'pre', [int(case.get('pre', False))])
            block(f, 'test', [[sid(s) for s in test]])
            for key, val in out.items():
                v = np.asarray(val)
                block(f, key, v if v.ndim == 2 else [v])
            if case['name'] == 'two':
                seen = run_auto(tabs, names, case['k'])
                block(f, 'auto_test', [seen['test']])
                block(f, 'auto_pc1', [seen['pc1']])
                block(f, 'auto_pc1_samples', [seen['pc1_samples']])
        print(case['name'], [x.shape for x in tabs], len(test))


main()
