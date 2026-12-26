# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""QIIME 2's objects as mieco's, and back."""

import biom
import numpy as np
import pandas as pd
import skbio
from scipy.sparse import csr_matrix, issparse

import mieco


def study(table, tree=None):
    """A biom.Table (features by samples, sparse) as a mieco.Dataset, never made dense here."""
    return mieco.Dataset(
        table.matrix_data, margin=2, samples=list(table.ids()), features=list(table.ids(axis="observation")), tree=None if tree is None else newick(tree)
    )


def newick(file):
    """The tree of a NewickFormat, whose names keep their underscores, as QIIME 2 has them."""
    with open(str(file), encoding="utf-8") as f:
        return mieco.read_tree(f.read(), underscores=True)


def distances(dm):
    return pd.DataFrame(dm.data, index=dm.ids, columns=dm.ids)


def metadata(md):
    return md.to_dataframe()


def to_alpha(result):
    return pd.Series(np.asarray(result), index=result.names, name=result.fn or "alpha")


def to_distances(result):
    return skbio.DistanceMatrix(result.to_square(), ids=result.labels)


def to_ordination(result):
    """Samples' scores as skbio.OrdinationResults. What a method lacks (NMDS has no eigenvalues) is 0, as in q2-diversity's umap."""
    names, axes = result.dimnames
    n, attrs = len(axes), result.attrs
    values = {}
    for key in ("eig", "prop"):
        x = attrs.get(key)
        x = list(x.values()) if isinstance(x, dict) else [] if x is None else np.atleast_1d(np.asarray(x, float))
        values[key] = pd.Series([float(v) for v in x[:n]] + [0.0] * (n - len(x[:n])), index=range(n))
    return skbio.OrdinationResults(
        short_method_name=(result.fn or "ord")[:20],
        long_method_name=result.title or result.fn or "",
        eigvals=values["eig"],
        proportion_explained=values["prop"],
        samples=pd.DataFrame(np.asarray(result), index=names, columns=range(n)),
    )


def to_table(result):
    """A table, whose samples are in rows, as one of features by samples."""
    samples, features = result.dimnames
    values = result.values.T
    return biom.Table(csr_matrix(values) if issparse(values) else values, observation_ids=features, sample_ids=samples)


def to_differential(result):
    """A row per feature and covariate as a row per feature, whose columns are named for the covariate; numbers alone."""
    x = result.to_frame()
    by = next((c for c in ("covariate", "group", "comparison") if c in x and x[c].nunique() > 1), None)
    given = [c for c in x.columns if c not in ("feature", by) and (pd.api.types.is_numeric_dtype(x[c]) or pd.api.types.is_bool_dtype(x[c]))]
    if by is None:
        if x["feature"].duplicated().any():
            by = x.groupby("feature").cumcount().astype(str)
        else:
            out = x.set_index("feature")[given]
    if by is not None:
        key = x[by].astype(str) if isinstance(by, str) else by
        out = pd.concat({k: x[key == k].set_index("feature")[given] for k in dict.fromkeys(key)}, axis=1)
        out.columns = [f"{k}: {c}" for k, c in out.columns]
    out.index = out.index.astype(str)
    out.index.name = "id"
    return out.astype(float)
