# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""QIIME 2's objects as mieco's, and back."""

import csv
import os
import tempfile

import biom
import numpy as np
import pandas as pd
import skbio
from scipy.sparse import csr_matrix, issparse

import mieco


def study(table, tree=None, taxonomy=None):
    """A biom.Table (features by samples, sparse) as a mieco.Dataset, never made dense here."""
    features = list(table.ids(axis="observation"))
    return mieco.Dataset(
        table.matrix_data, margin=2, samples=list(table.ids()), features=features,
        tree=None if tree is None else newick(tree), taxonomy=None if taxonomy is None else ranks(taxonomy, features),
    )  # fmt: skip


def ranks(taxonomy, features):
    """The lineages of FeatureData[Taxonomy] ("d__Bacteria; p__Bacillota") as a table of these features by ranks.

    mieco takes them apart as those of a BIOM table, and names the ranks ("Phylum"): so it reads them as one.
    """
    lacking = [f for f in features if f not in taxonomy.index]
    if lacking:
        raise ValueError(f"The taxonomy lacks {len(lacking)} of the table's features: {', '.join(lacking[:5])}{', ...' if len(lacking) > 5 else ''}.")
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, "taxonomy.tsv")
        with open(path, "w", encoding="utf-8", newline="") as f:
            f.write("#OTU ID\tsample\ttaxonomy\n")
            f.writelines(f"{name}\t1\t{lineage}\n" for name, lineage in taxonomy.loc[features].items())
        return mieco.read_biom(path).taxonomy


def by_name(words, several):
    """"Other=black" and the like as a dict, when every word has a name, as on mieco's command line; else the words.

    ``several``: a name can have several values, and has a list of them.
    """
    pairs = [w.partition("=") for w in words]
    if not all(name and value for name, _, value in pairs):
        return words
    out = {}
    for name, _, value in pairs:
        if name in out and not several:
            raise ValueError(f'"{name}" is named twice.')
        out.setdefault(name, []).append(value)
    return out if several else {name: value for name, (value,) in out.items()}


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


def write_table(table, path):
    """{column: values} as tab-separated text, as the command line writes it; a missing value is nothing."""
    with open(path, "w", encoding="utf-8", newline="") as f:
        write = csv.writer(f, delimiter="\t", lineterminator="\n")
        write.writerow(table)
        write.writerows(["" if v is None or v != v else str(v).upper() if isinstance(v, (bool, np.bool_)) else v for v in row] for row in zip(*table.values()))


# The columns by which a differential abundance table has several rows of a feature.
ROWS_OF_ONE = ("split", "level", "covariate", "group", "comparison")


def by_feature(result):
    """The table with a row per feature: a column for each covariate (or comparison, or level) and column, "dietfibre: log_fc".

    As QIIME 2's metadata has it: numbers, or text, in which true and false are too.
    """
    x = result.to_frame()
    keys = [c for c in x.columns if c != "feature" and (c in ROWS_OF_ONE or c in (result.attrs.get("split") or ())) and x[c].nunique(dropna=False) > 1]
    several = x["feature"].duplicated().any()
    if several:
        key = x[keys].astype(str).agg(", ".join, axis=1) if keys else pd.Series("", index=x.index)
        if pd.concat([x["feature"], key], axis=1).duplicated().any():  # (Nothing says what tells them apart.)
            key = key + x.groupby(["feature", key]).cumcount().map(lambda n: f" {n + 1}")
        x = x.drop(columns=keys)
        x = {k: x[key == k].set_index("feature") for k in dict.fromkeys(key)}
        x = pd.concat({f"{k}: {c}": part[c] for k, part in x.items() for c in part}, axis=1, sort=False)
    else:
        x = x.set_index("feature")
    for c in x:
        if pd.api.types.is_bool_dtype(x[c]) or x[c].map(lambda v: isinstance(v, (bool, np.bool_)) or v is None or v != v).all() and x[c].notna().any() and x[c].dtype == object:
            x[c] = x[c].map({True: "true", False: "false"})
        if pd.api.types.is_numeric_dtype(x[c]):
            x[c] = x[c].astype(float)
        else:
            x[c] = x[c].astype(object).where(x[c].notna(), None)
    x.index = x.index.astype(str)
    x.index.name = "id"
    return x


def to_differential(result):
    """by_feature()'s numbers alone, true and false as 1 and 0: what FeatureData[Differential] takes."""
    out = {}
    for c, v in by_feature(result).items():
        if pd.api.types.is_numeric_dtype(v):
            out[c] = v
        elif v.notna().any() and v.dropna().isin(["true", "false"]).all():
            out[c] = v.map({"true": 1.0, "false": 0.0}).astype(float)
    return pd.DataFrame(out)
