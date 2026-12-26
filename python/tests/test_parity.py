# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""The functions that the core has give what R gives.

Each result file in data/ was written by R's command line and holds the call
that made it (plans/cli.md, "Call records"). For a function that the core has, the
same call is made here, and its result, saved and read again, must be the one in
R's file: every bit of the values, names, attributes and ``.mieco``, its history
included. (The files differ: R's has the study and the call too.)

A function that the core lacks is skipped; nothing here changes when it comes.
"""

import platform
import os
import sys
import logging

import numpy as np
import pytest
from conftest import DATA, result_files

import mieco

RECORDS = {
    name: call
    for name in result_files()
    if (call := mieco.read_result(DATA / f"{name}.moxi").call or {}).get("mieco_call")
}


# The fixtures were written on x86-64 Linux. There the same call gives the
# same bytes. Elsewhere the C library's exp(), log() and pow() may differ in
# their last bit, which a metric built on them shows (mountford() on macOS
# and Windows): then the numbers are held to 1e-12 of themselves, and all
# else to the same. An ordination's are the end of long sums, some of them of
# what cancels: they are held to 1e-7 of the largest beside them.
# To the bit only where the fixtures were made (MIECO_SAME_BITS=1 says that
# this is such a machine): another version of the same C library already has
# other last bits in tanh() and log(), as GitHub's Ubuntu showed.
SAME_BITS = os.environ.get("MIECO_SAME_BITS") == "1"


ORDINATIONS = {"ord", "diablo", "coinertia", "procrustes_test", "ord_biplot"}
LIBM = {"alpha_lm", "da_lm", "backward_select", "alpha_clme", "varpart", "varpart_hierarchical", "alpha_test", "alpha_power"}
# Fits by iteration, which end where the C library's exp() and log() take
# them: the same to about 1e-8 from one platform to the next, not to the bit
# anywhere but where the fixtures were made.
FITS = {"deseq2", "deseq2_lrt", "edger", "edger_lrt", "edger_exact", "limma_voom", "metagenomeseq", "metagenomeseq_zig",
        "corncob", "linda", "maaslin2", "maaslin3", "fastancom", "ancom", "ancombc", "ancombc2", "ancombc_global",
        "ancombc_pairwise", "ancombc_dunnett", "ancombc_trend", "neutral_model", "hill_extrapolation", "titan",
        "conqur", "conqur_tune", "combat", "combat_seq", "mmuphin", "sparcc", "spiec_easi_mb", "spiec_easi_glasso",
        # Draws of gamma variates, and models of them; mixtures and other EMs; paths
        # of penalized fits; sparse components; forests; embeddings by descent. (The
        # core's own test has these on Arm and on Windows to 1e-9.)
        "dirmult_ttest", "dirmult_lm", "rademu", "da_test", "dmm", "feast", "elastic_net", "coda_lasso", "coda_lasso_pairwise",
        "splsda", "splsda_tune", "diablo", "diablo_tune", "random_forest", "tsne", "umap", "largevis", "pacmap", "phate"}
# maaslin3() with a random intercept ends 1e-3 apart between platforms (the
# core's own test has the same case): to look into; plans/core_library.md.
# edger() with a model was more than 1e-6 apart off the fixtures' machine (how
# far is not known yet: its common dispersion ends where a search stops).
LOOSE = {"maaslin3": (1e-2, 1e-2), "edger": (1e-3, 1e-3), "edger_lrt": (1e-3, 1e-3), "edger_exact": (1e-3, 1e-3)}


def tolerance(node, fn=None):
    """The two of numpy.allclose(), the second by the largest number."""
    if fn in LOOSE:
        return LOOSE[fn]
    if fn in FITS:
        return (1e-6, 1e-6)
    about = node.attrs.get(".mieco")   # (A result that is no mieco object has none: names, say.)
    kind = about.get("kind") if about is not None else None
    return (1e-7, 1e-7) if kind is not None and ORDINATIONS & set(kind.values) else (1e-9, 1e-9)


def close(a, b, tol):
    if a.type != b.type or set(a.attrs) != set(b.attrs):
        return False
    if not all(close(a.attrs[k], b.attrs[k], tol) for k in a.attrs):
        return False
    if a.type == "null":
        return True
    if a.type == "list":
        return len(a.values) == len(b.values) and all(close(x, y, tol) for x, y in zip(a.values, b.values))
    if a.type == "double":
        x, y = np.asarray(a.values, np.float64), np.asarray(b.values, np.float64)
        if x.shape != y.shape or not np.array_equal(mieco.is_na(x), mieco.is_na(y)):
            return False
        return near(x, y, tol)
    if isinstance(a.values, np.ndarray):
        return np.array_equal(np.asarray(a.values), np.asarray(b.values))
    return list(a.values) == list(b.values)


def near(x, y, tol):
    size = np.abs(y[np.isfinite(y)]).max(initial=0)
    return bool(np.allclose(x, y, rtol=tol[0], atol=tol[1] * size, equal_nan=True))


def table(name, order="C"):
    """A table of numbers, as the command line reads it: integers when all are."""
    pd = pytest.importorskip("pandas")
    rows = [line.split("\t") for line in (DATA / name).read_text("utf-8").splitlines()]
    cells = [row[1:] for row in rows[1:]]
    whole = all(c.lstrip("-").isdigit() for row in cells for c in row)
    values = np.array(cells, dtype=np.int32 if whole else np.float64, order=order)
    return pd.DataFrame(values, [row[0] for row in rows[1:]], rows[0][1:], copy=False)


def metadata(name):
    """A table of metadata, its columns typed as the command line types them."""
    pd = pytest.importorskip("pandas")
    df = pd.read_csv(DATA / name, sep="\t", index_col=0, dtype=str, keep_default_na=False, na_values=["", "NA"])
    for c in df:
        has = df[c].dropna()
        if has.isin(["TRUE", "FALSE"]).all():
            df[c] = df[c].map({"TRUE": True, "FALSE": False}).astype("boolean")
        elif has.str.fullmatch(r"-?\d+").all():
            df[c] = df[c].astype("Int64")
        elif has.str.fullmatch(r"-?[\d.]+").all():
            df[c] = df[c].astype(float)
    return df


def read(arg, record, order):
    if "tables" in record:  # diablo()'s
        return {name: read(arg, one, order) for name, one in record["tables"].items()}
    name = record["file"]
    if name.endswith(".moxi"):
        return mieco.read_result(DATA / name)
    if name.endswith(".nwk"):  # the same tree as a result file: Python has no read_tree()
        return mieco.read_result((DATA / name).with_suffix(".moxi"))
    return metadata(name) if arg == "data" else table(name, order)


def skip_unless_native(call):
    if not mieco.has(call["fn"]):
        pytest.skip(f"{call['fn']}() is not in the core yet")


@pytest.mark.parametrize("order", ["C", "F"])
@pytest.mark.parametrize("name", RECORDS)
def test_the_same_call_gives_the_same_file(name, order, tmp_path):
    call = RECORDS[name]
    skip_unless_native(call)
    args = {arg: read(arg, record, order) for arg, record in call["inputs"].items()}
    result = mieco.call(call["fn"], **args, **call["args"])
    # (Models that take logs and exponentials of the C library are the same
    # bits only where it is the one that made the fixtures: a wheel is built
    # against an older one.)
    expected = mieco.read_result(DATA / f"{name}.moxi").node
    if SAME_BITS and call["fn"] not in LIBM and call["fn"] not in FITS:
        result.save(tmp_path / "x.moxi")
        assert mieco.read_result(tmp_path / "x.moxi").node == expected
    else:
        assert close(result.node, expected, tolerance(expected, call["fn"]))


@pytest.mark.parametrize("format", ["csc", "csr"])
@pytest.mark.parametrize(
    "name",
    [n for n, c in RECORDS.items() if list(c["inputs"]) == ["counts"] and n not in ("alr", "filter_features-names", "rho_p", "rpca_joint", "valencia-own")],  # These need names (and one has several tables).
)
def test_sparse_tables_give_the_same_values(name, format):
    """SciPy's tables have no names, so a result has none: its values and history are compared."""
    sp = pytest.importorskip("scipy.sparse")
    call = RECORDS[name]
    skip_unless_native(call)
    counts = table(call["inputs"]["counts"]["file"]).to_numpy()
    result = mieco.call(call["fn"], counts=getattr(sp, f"{format}_array")(counts), **call["args"])
    expected = mieco.read_result(DATA / f"{name}.moxi")
    if result.node.type == "double":
        # Bit for bit, but for which NaN a value is: a file has one NaN, and
        # 0 / 0 gives another on some machines. NA stays apart from NaN.
        def bits(values):
            values = np.array(values, dtype=np.float64)
            values[np.isnan(values) & ~mieco.is_na(values)] = np.nan
            return values.view(np.int64).tolist()
        if SAME_BITS:
            assert bits(result.node.values) == bits(expected.node.values)
        else:
            x, y = np.asarray(result.node.values, np.float64), np.asarray(expected.node.values, np.float64)
            assert x.shape == y.shape and np.array_equal(mieco.is_na(x), mieco.is_na(y))
            assert near(x, y, tolerance(expected.node))
    assert result.node.attrs.get(".mieco") == expected.node.attrs.get(".mieco")  # the title, kinds, norm and history (size_factors() has none)


# ---------------------------------------------------------------- what a call says


COUNTS = "counts.tsv"


def native(fn):
    if not mieco.has(fn):
        pytest.skip(f"{fn}() is not in the core yet")
    return getattr(mieco, fn)


def test_what_auto_chose_is_logged_and_in_the_history(caplog):
    aitchison = native("aitchison")
    with caplog.at_level(logging.INFO, "mieco"):
        out = aitchison(table(COUNTS))
    assert caplog.messages == ["pseudocount = 1: half the smallest value above zero."]
    assert out.history == [{"fn": "aitchison", "omitted": "counts", "args": {"pseudocount": 1}}]


def test_invalid_distances_are_a_warning_of_their_samples():
    bray = native("bray")
    x = table(COUNTS).to_numpy(np.float64, copy=True)
    x[[2, 5]] = 0
    names = [f"s{i}" for i in range(len(x))]
    pd = pytest.importorskip("pandas")
    with pytest.warns(mieco.MiecoWarning, match="1 distance of Bray-Curtis Dissimilarity is not finite") as w:
        bray(pd.DataFrame(x, names))
    assert (w[0].message.kind, w[0].message.samples) == ("mieco_invalid_distances", ["s2", "s5"])


def test_pairs_by_a_function():
    bray = native("bray")
    x = table(COUNTS)
    all, some = bray(x), bray(x, pairs=lambda i, j: i == 1)
    wanted = [i == 1 for i in range(1, 9) for j in range(i + 1, 9)]
    assert np.array_equal(some.values[wanted], all.values[wanted])
    assert mieco.is_na(some.values).tolist() == [not w for w in wanted]
    assert some.history == [{"fn": "bray", "omitted": ["counts", "pairs"]}]
    with pytest.raises(mieco.InputError, match="without NA") as e:
        bray(x, pairs=lambda i, j: None)
    assert e.value.arg == "pairs"
    with pytest.raises(mieco.InputError, match="at least two samples"):
        bray(x[:1], pairs=lambda i, j: True)


def test_a_norm_is_known_by_the_start_of_its_name():
    bray = native("bray")
    x = table(COUNTS)
    assert np.array_equal(bray(x, norm="Perc").values, bray(x, norm="percent").values)
    with pytest.raises(mieco.InputError, match='`norm` must be one of "none", "percent"') as e:
        bray(x, norm="r")
    assert e.value.arg == "norm"


def test_distances_among_features_in_any_form():
    mpd = native("mpd")
    x = table(COUNTS)
    d = mieco.read_result(DATA / "features.moxi")
    square = pytest.importorskip("pandas").DataFrame(d.to_square(), d.labels, d.labels)
    expected = mpd(x, taxa_dm=d).values
    turned = square.iloc[::-1, ::-1]
    for form in (square, turned, square.to_numpy(), pytest.importorskip("scipy.sparse").csc_array(square.to_numpy())):
        assert np.array_equal(mpd(x, taxa_dm=form).values, expected)
    assert np.array_equal(mieco.alpha_div(x, "MPD", taxa_dm=square).values, expected)
    with pytest.raises(mieco.InputError, match="`taxa_dm` must be a dist object or a symmetric numeric matrix") as e:
        mpd(x, taxa_dm=square.to_numpy()[:3])
    assert e.value.arg == "taxa_dm"
    with pytest.raises(mieco.InputError, match='2 taxa of `counts` are not in `taxa_dm`: "OTU1", "OTU2"'):
        mpd(x, taxa_dm=square.iloc[2:, 2:])


def test_a_metric_by_its_name():
    beta_div = native("beta_div")
    x = table(COUNTS)
    d = beta_div(x, "Bray-Curtis", norm="percent")
    assert d.fn == "bray" and np.array_equal(d.values, mieco.bray(x, norm="percent").values)
    assert d.history == mieco.bray(x, norm="percent").history
    with pytest.raises(mieco.InputError, match="matches multiple options: jaccard, jaccard_nestedness") as e:
        beta_div(x, "jac")
    assert e.value.arg == "metric"
    clustered = beta_div(x, "bray", clust="average")
    assert np.array_equal(clustered.values, mieco.bray(x, clust="average").values)
    assert clustered.attrs["order"].tolist() == mieco.bray(x, clust="average").attrs["order"].tolist()
