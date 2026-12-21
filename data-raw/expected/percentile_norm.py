# q2-perc-norm's outputs for tests/full/{build,validation}/test-percentile_norm.r (see
# data-raw/expected/percentile_norm.r, which writes the inputs and then the
# fixture). Runs q2-perc-norm's own percentile_normalize() (commit f8492bc
# of github.com/cduvallet/q2-perc-norm, BSD-3), from a checkout given as the
# first argument, with QIIME 2's MetadataColumn replaced by a minimal
# stand-in (only filter_ids(), drop_missing_values(), ids and to_series()
# are used) so that QIIME 2 itself isn't needed:
#
#     python3 data-raw/expected/percentile_norm.py <q2-perc-norm checkout>
#
# (run with SciPy 1.18.1, pandas 3.1.2, NumPy 2.5.5, biom-format 2.1.18.)
# For every case but `rng`, np.random.uniform(0, zero_val, size) is replaced
# by zero_val times the draws (draws.tsv) of the frame's samples and kept
# features, read from the caller's `df`; `rng` uses NumPy's generator, seeded
# with 1. Writes q2_<case>.tsv: features x samples, as percentile_normalize()
# returns them.

import importlib.util
import os
import sys
import types

import numpy as np
import pandas as pd


class MetadataColumn:
    def __init__(self, series):
        self.series = series

    def filter_ids(self, ids):
        return MetadataColumn(self.series.loc[[i for i in ids if i in self.series.index]])

    def drop_missing_values(self):
        return MetadataColumn(self.series.dropna())

    @property
    def ids(self):
        return list(self.series.index)

    def to_series(self):
        return self.series


qiime2 = types.ModuleType('qiime2')
qiime2.MetadataColumn = MetadataColumn
sys.modules['qiime2'] = qiime2

spec = importlib.util.spec_from_file_location(
    'q2_perc_norm_methods', os.path.join(sys.argv[1], 'q2_perc_norm', '_methods.py'))
q2 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(q2)

import biom

out = 'data-raw/expected/percentile_norm'
counts = pd.read_csv(os.path.join(out, 'counts.tsv'), sep='\t', index_col=0)
meta   = pd.read_csv(os.path.join(out, 'meta.tsv'), sep='\t', index_col=0)
draws  = pd.read_csv(os.path.join(out, 'draws.tsv'), sep='\t', index_col=0)

rel   = counts.div(counts.sum(axis=1), axis=0)
table = biom.Table(rel.T.values, observation_ids=list(rel.columns), sample_ids=list(rel.index))

real_uniform = np.random.uniform


def fixed_uniform(low, high, size):
    df = sys._getframe(1).f_locals['df']
    return low + (high - low) * draws.loc[df.index, df.columns].values


def run(case, otu_thresh, by_batch, fixed):
    np.random.uniform = fixed_uniform if fixed else real_uniform
    np.random.seed(1)
    res = q2.percentile_normalize(
        table, MetadataColumn(meta['status']),
        MetadataColumn(meta['batch']) if by_batch else None,
        n_control_thresh=10, otu_thresh=otu_thresh)
    df = res.to_dataframe(dense=True)
    df.to_csv(os.path.join(out, 'q2_' + case + '.tsv'), sep='\t', float_format='%.17g')


run('draws',  0.3, True,  True)
run('zero',   0.0, True,  True)
run('strict', 0.6, True,  True)
run('single', 0.3, False, True)
run('rng',    0.3, True,  False)
