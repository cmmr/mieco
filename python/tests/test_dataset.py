# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Datasets: moxi files, BIOM tables and studies made of objects, and calls with them."""

import gc
import gzip
import threading

import numpy as np
import pytest

import mieco
from mieco import NA, Dataset

pd = pytest.importorskip("pandas")

SAMPLES = [f"S{k + 1}" for k in range(8)]
FEATURES = [f"F{k + 1}" for k in range(5)]
COUNTS = np.array([[(i * 7 + j * 13 + i * j) % 11 * ((i + j) % 3 > 0) + (j == 0) for j in range(5)] for i in range(8)], np.float64)
TREE = "((F1:1,F2:2):0.5,(F3:1,(F4:0.25,F5:1):1):0.5);"


@pytest.fixture
def table():
    return pd.DataFrame(COUNTS, index=SAMPLES, columns=FEATURES)


@pytest.fixture
def meta():
    return pd.DataFrame(
        {
            "site": ["a", "b"] * 4,
            "ph": [6.5, 7, np.nan, 7.5, 6, 6.25, 8, 7],
            "n": pd.array([1, None, 3, 4, 5, 6, 7, 8], "Int32"),
            "ok": pd.array([True, False, None, True, True, True, False, True], "boolean"),
            "size": pd.Categorical(["s", "l", "s", "m", None, "m", "s", "l"], ["s", "m", "l"], ordered=True),
            "day": pd.to_datetime(["2020-02-29", None, "1969-12-31"] + ["2024-01-01"] * 5),
        },
        index=SAMPLES,
    )


@pytest.fixture
def taxonomy():
    return pd.DataFrame({"Phylum": ["P1", "P1", "P2", "P2", None], "Genus": ["G1", None, "G3", "G4", "G5"]}, index=FEATURES)


@pytest.fixture
def study(table, meta, taxonomy):
    return Dataset(table, data=meta, taxonomy=taxonomy, tree=TREE)


def same(a, b):
    """The same values, whatever made them."""
    return np.array_equal(np.asarray(a), np.asarray(b), equal_nan=True)


def test_what_it_holds(study, table, meta, taxonomy):
    assert study.samples == SAMPLES and study.features == FEATURES and study.matrix == "counts"
    assert same(study.counts, COUNTS) and study.counts.dtype == np.float64
    data = study.data
    assert list(data.columns) == list(meta.columns) and list(data.index) == SAMPLES
    assert data["site"].tolist() == meta["site"].tolist() and same(data["ph"], meta["ph"])
    assert data["n"].isna().tolist() == meta["n"].isna().tolist() and data["n"].iloc[2] == 3
    assert data["size"].cat.categories.tolist() == ["s", "m", "l"] and data["size"].cat.ordered and data["size"].tolist()[:4] == ["s", "l", "s", "m"]
    assert data["day"].iloc[0] == (pd.Timestamp("2020-02-29") - pd.Timestamp(0)).days
    assert study.taxonomy.isna().to_numpy().tolist() == taxonomy.isna().to_numpy().tolist() and study.taxonomy["Genus"]["F3"] == "G3"
    assert sorted(study.tree["tip.label"].values) == FEATURES
    assert repr(study).startswith("<mieco.Dataset: counts, 8 samples by 5 features\n  samples: S1, S2") and "taxonomy: Phylum, Genus" in repr(study)
    bare = Dataset(COUNTS)
    assert bare.data is None and bare.tree is None and bare.taxonomy is None and bare.samples[:2] == ["1", "2"]
    assert same(Dataset(COUNTS.T, margin=2).counts, COUNTS)


def test_calls_give_what_the_pieces_give(study, table, meta):
    tree = mieco.read_tree(TREE)
    assert same(mieco.shannon(study), mieco.shannon(table)) and mieco.shannon(study).names == SAMPLES
    assert same(mieco.bray(study), mieco.bray(table))
    assert mieco.bray(study).labels == SAMPLES
    np.testing.assert_allclose(mieco.faith(study).values, mieco.faith(table, tree=tree).values, rtol=1e-14)
    np.testing.assert_allclose(mieco.faith(table, tree=study).values, mieco.faith(table, tree=tree).values, rtol=1e-14)
    # A table that comes back has its samples in rows.
    got, want = mieco.normalize(study, "percent"), mieco.normalize(table, "percent")
    assert same(got, want) and got.dimnames == want.dimnames
    assert same(mieco.rarefy(study, depth=5, warn=False), mieco.rarefy(table, depth=5, warn=False))
    # The metadata, given and found.
    want = mieco.da_wilcoxon(table, "site", data=meta)
    assert mieco.da_wilcoxon(table, "site", data=study) == want
    found = mieco.da_wilcoxon(study, "site")
    assert found.values["p_value"].tolist() == want.values["p_value"].tolist()
    with pytest.warns(mieco.MiecoWarning, match="7 samples remain"):
        a = mieco.da_lm(study, "~ ph")
    with pytest.warns(mieco.MiecoWarning, match="7 samples remain"):
        b = mieco.da_lm(table, "~ ph", data=meta)
    assert same(a.values["p_value"], b.values["p_value"])
    # Not the name of a method, nor a column that isn't there.
    with pytest.raises(mieco.InputError):
        mieco.da_wilcoxon(study, "nope")
    with pytest.raises(mieco.InputError, match="has no tree"):
        mieco.faith(table, tree=Dataset(table))
    assert same(mieco.bray(study, pairs=lambda i, j: i == 1), mieco.bray(table, pairs=lambda i, j: i == 1))


def test_covariates_from_a_study():
    """`given`, where it is a table: a Dataset is its metadata, as it is as `data`."""
    rng = np.random.default_rng(1)
    names = [f"S{i}" for i in range(40)]
    x = pd.DataFrame(rng.poisson(20, (40, 6)) + 1.0, index=names, columns=list("abcdef"))
    data = pd.DataFrame({"age": rng.normal(35, 9, 40), "ph": rng.normal(6, 1, 40)}, index=names)
    y = x["a"] / x["b"] + data["ph"]
    study, bare = Dataset(x, data=data), Dataset(x)
    for fn, args in (
        ("elastic_net", {"counts": x, "y": y, "lambda": 0.1}),
        ("coda_lasso", {"counts": x, "y": y, "lambda": 0.1}),
        ("coda_lasso_pairwise", {"counts": x, "y": y, "lambda": 0.1}),
        ("cross_assoc", {"x": x, "y": y.to_frame("y")}),
    ):
        assert mieco.call(fn, given=study, **args) == mieco.call(fn, given=data, **args)
        assert mieco.call(fn, given=data.rename_axis(".sample").reset_index()[::-1].reset_index(drop=True), **args) == mieco.call(fn, given=data, **args)
        with pytest.raises(mieco.InputError, match="`given`: the dataset has no metadata") as e:
            mieco.call(fn, given=bare, **args)
        assert e.value.arg == "given"
    with pytest.raises(mieco.InputError, match="`given` must name columns of `data`"):
        mieco.da_test(x, "linda", y, given=study)


def test_a_column_that_the_metadata_lacks(study, table, meta):
    """The message names the column, and is what `data` given by itself gives."""
    for args in (dict(groups="zzz"), dict(groups="site", split="zzz"), dict(groups="a b")):
        with pytest.raises(mieco.InputError, match="must be the name of a column of `data`, but '(zzz|a b)' is not one") as a:
            mieco.da_wilcoxon(study, **args)
        with pytest.raises(mieco.InputError) as b:
            mieco.da_wilcoxon(table, data=meta, **args)
        assert str(a.value) == str(b.value) and a.value.arg == b.value.arg
    with pytest.raises(mieco.InputError, match="Not found in `data`: 'zzz'"):
        mieco.da_lm(study, "~ site + zzz")
    with pytest.raises(mieco.InputError, match="Not found in `data`: 'zzz'"):
        mieco.da_lm(study, "~ zzz")
    assert mieco.da_wilcoxon(study, groups=["a", "b"] * 4).to_frame().equals(mieco.da_wilcoxon(table, groups=["a", "b"] * 4).to_frame())


def test_files(study, tmp_path, monkeypatch):
    monkeypatch.setenv("SOURCE_DATE_EPOCH", "1700000000")
    study.save(tmp_path / "a.moxi")
    study.save(tmp_path / "b.moxi")
    assert (tmp_path / "a.moxi").read_bytes() == (tmp_path / "b.moxi").read_bytes()
    study.save(tmp_path / "a.moxi.gz")
    for name in ("a.moxi", "a.moxi.gz"):
        back = mieco.read_moxi(tmp_path / name)
        assert same(back.counts, study.counts) and back.samples == study.samples
        assert back._part("data") == study._part("data") and back._part("taxonomy") == study._part("taxonomy") and back.tree == study.tree
    # A file that a dataset came from can go.
    (tmp_path / "a.moxi").unlink()
    assert same(mieco.shannon(back), mieco.shannon(study))
    # Sparse, when asked for.
    wide = np.zeros((8, 50))
    wide[:, 3] = 1.5
    wide[2, 40] = NA
    Dataset(wide).save(tmp_path / "s.moxi")
    dense, sparse = mieco.read_moxi(tmp_path / "s.moxi"), mieco.read_moxi(tmp_path / "s.moxi", sparse=True)
    assert isinstance(dense.counts, np.ndarray) and sparse.counts.nnz == 9 and same(sparse.counts.toarray(), dense.counts)
    with pytest.raises(mieco.InputError, match='has no matrix "x"'):
        mieco.read_moxi(tmp_path / "s.moxi", matrix="x")
    (tmp_path / "bad.moxi").write_bytes((tmp_path / "b.moxi").read_bytes()[:-50])
    with pytest.raises(mieco.InputError, match="bad.moxi"):
        mieco.read_moxi(tmp_path / "bad.moxi")
    assert sorted(p.name for p in tmp_path.iterdir()) == ["a.moxi.gz", "b.moxi", "bad.moxi", "s.moxi"]


def test_biom(study, table, taxonomy, tmp_path):
    for name, kept in (("x.biom", True), ("x.tsv", False), ("x.json.gz", True)):
        study.save(tmp_path / name)
        back = mieco.read_biom(tmp_path / name)
        assert same(back.counts, COUNTS) and back.features == FEATURES
        assert back._part("taxonomy") == study._part("taxonomy")
        assert (back.data is not None) == kept
    assert (tmp_path / "x.tsv").read_text("utf-8").startswith("# Constructed from biom file\n#OTU ID\tS1\t")
    assert mieco.read_biom(tmp_path / "x.tsv").counts.dtype == np.int32
    mieco.write_biom(table, tmp_path / "y.tsv.gz", taxonomy=taxonomy, format="table")
    assert gzip.decompress((tmp_path / "y.tsv.gz").read_bytes()) == (tmp_path / "x.tsv").read_bytes()
    with pytest.raises(mieco.InputError, match="`format` must be"):
        mieco.write_biom(table, tmp_path / "z", format="hdf5")
    with pytest.raises(TypeError, match="those of the dataset"):
        mieco.write_biom(study, tmp_path / "z", data={"a": [1]})
    # Names that differ in letter case alone are one name in a file.
    row = '{"id":"%s","metadata":{"Site":"a","site":%d}}'
    (tmp_path / "case.biom").write_text(
        '{"matrix_type":"dense","matrix_element_type":"int","shape":[1,2],"data":[[1,2]],"rows":[{"id":"F1","metadata":null}],"columns":['
        + row % ("S1", 1) + "," + row % ("S2", 2) + "]}"
    )
    with pytest.warns(mieco.MiecoWarning, match="was renamed.*'site' is 'site_1'"):
        renamed = mieco.read_biom(tmp_path / "case.biom")
    assert list(renamed.data.columns) == ["Site", "site_1"]
    for data, words in (
        (b"\x89HDF\r\n\x1a\n\0\0", "biom convert --to-json"),
        (b"#OTU ID\tS1\tS1\nF1\t1\t2\n", 'two samples with the name "S1"'),
        (b"#OTU ID\tS1\nF1\tx\n", "'x' is not a number"),
        (b"{}", "can't be read as a BIOM table"),
        (b"#OTU ID\tS\xe9\n", "not in UTF-8"),
        (b"\x1f\x8b\x08", "damaged or not complete"),
    ):
        (tmp_path / "bad").write_bytes(data)
        with pytest.raises(mieco.InputError, match=words):
            mieco.read_biom(tmp_path / "bad")


def test_what_is_refused(table, meta):
    with pytest.raises(mieco.InputError, match='two samples with the name "a"'):
        Dataset(table.set_axis(["a", "a"] + SAMPLES[2:], axis=0))
    with pytest.raises(mieco.InputError, match="has no row names, and 3 rows for 8 samples"):
        Dataset(table, data={"x": [1, 2, 3]})
    with pytest.raises(mieco.InputError):
        Dataset("x")


def test_it_lives_as_long_as_it_is_used(table):
    study = Dataset(table)
    results = []
    threads = [threading.Thread(target=lambda s=study: results.extend(mieco.shannon(s).values.tolist() for _ in range(20))) for _ in range(4)]
    for t in threads:
        t.start()
    node = study.node
    del study
    gc.collect()
    assert same(mieco.call("shannon", counts=node), mieco.shannon(table))
    for t in threads:
        t.join()
    assert len(results) == 80 and all(r == results[0] for r in results)


def test_a_figure_with_the_metadata_of_a_study(tmp_path):
    x = np.array([[4, 0, 2, 1], [1, 3, 5, 0], [0, 7, 1, 2], [6, 1, 0, 3], [2, 2, 2, 9]])
    data = {"site": ["a", "b", "a", "b", "a"]}
    ord = mieco.pcoa(mieco.bray(x))
    figures = [ord.plot(groups="site", data=d) for d in (Dataset(x, data=data), data)]
    for k, f in enumerate(figures):
        f.save(tmp_path / f"{k}.svg")
    assert (tmp_path / "0.svg").read_bytes() == (tmp_path / "1.svg").read_bytes()
    with pytest.raises(mieco.InputError, match="no metadata"):
        ord.plot(groups="site", data=Dataset(x))


def test_a_table_that_is_mostly_missing(tmp_path):
    # The file stores it without its missing cells, and with the zeros that are known.
    x = np.full((40, 25), np.nan)
    x[[0, 3, 3, 39], [1, 2, 24, 0]] = [4, 0, 2.5, 7]
    x[5] = np.arange(25)
    study = Dataset(x)
    study.save(tmp_path / "x.moxi")
    assert (tmp_path / "x.moxi").stat().st_size < 4000
    for sparse in (False, True):  # (As a sparse table, what it leaves out would be zeros.)
        back = mieco.read_moxi(tmp_path / "x.moxi", sparse=sparse)
        assert isinstance(back.counts, np.ndarray) and same(back.counts, x) and same(study.counts, x)
        assert same(mieco.observed(back).values, mieco.observed(x).values) and np.isnan(mieco.observed(back).values[0])
    # A sparse one with a missing cell: that one alone is missing.
    sp = pytest.importorskip("scipy.sparse")
    y = np.zeros((40, 25))
    y[[0, 3, 39], [1, 24, 0]] = [4, np.nan, 7]
    Dataset(sp.csr_array(y)).save(tmp_path / "y.moxi")
    assert same(mieco.read_moxi(tmp_path / "y.moxi").counts, y)
    assert same(mieco.read_moxi(tmp_path / "y.moxi", sparse=True).counts.toarray(), y)


@pytest.fixture
def cases_edge(tmp_path):
    """A file of eight matrices without a default, from the command line's cases."""
    import base64
    import json
    from pathlib import Path

    cases = Path(__file__).parents[2] / "src/cli/tests/cases.json"
    if not cases.exists():
        pytest.skip("the command line's cases are not here")
    path = tmp_path / "edge.moxi"
    path.write_bytes(base64.b64decode(json.loads(cases.read_text(encoding="utf-8"))["files"]["edge.moxi"]["base64"]))
    return path


@pytest.fixture
def visits(table):
    data = pd.DataFrame({"who": ["anna", "ben"] * 4, "day": [0, 0, 7, 7, 14, 14, 21, 21], "arm": ["x", "y"] * 4, "other": list("ppqqppqq")}, index=SAMPLES)
    return table, data


def test_columns_by_their_names(visits, tmp_path):
    """Subjects and times, of a study and of the file that it writes: the same as of plain tables."""
    table, data = visits
    study = Dataset(table, data=data)
    study.save(tmp_path / "x.moxi")
    back = mieco.read_moxi(tmp_path / "x.moxi")
    assert back.data["who"].tolist() == data["who"].tolist()

    dm, x = mieco.bray(table), mieco.shannon(table)
    named = {"subjects": "who", "states": "day"}
    for d in (study, back):
        a, b = mieco.nmit(d, "who"), mieco.nmit(table, subjects="who", data=data)
        assert same(a.values, b.values) and a.history[-1]["args"] == b.history[-1]["args"]
        assert same(mieco.ctf(d, **named).values, mieco.ctf(table, data=data, **named).values)
        assert same(mieco.first_distances(dm, data=d, **named)["distance"].values, mieco.first_distances(dm, data=data, **named)["distance"].values)
        assert same(mieco.first_differences(x, data=d, **named)["difference"].values, mieco.first_differences(x, data=data, **named)["difference"].values)
        assert same(
            mieco.subject_summary(x, data=d, measure="slope", **named).to_frame()["shannon"], mieco.subject_summary(x, data=data, measure="slope", **named).to_frame()["shannon"]
        )
        assert same(
            mieco.principal_response_curves(d, treatment="arm", time="day", permutations=0)["coefficients"].values["PRC1"],
            mieco.principal_response_curves(table, treatment="arm", time="day", data=data, permutations=0)["coefficients"].values["PRC1"],
        )
    assert same(mieco.nmit(study, subjects="other").values, mieco.nmit(table, subjects="other", data=data).values)

    # What is needed can't be left out, and None is none.
    with pytest.raises(TypeError, match="subjects"):
        mieco.nmit(study)
    with pytest.raises(mieco.InputError, match="`subjects` is required") as e:
        mieco.nmit(study, subjects=None)
    assert e.value.arg == "subjects"
    with pytest.raises(TypeError, match="keys"):
        Dataset(table, data=data, keys={"subject": "who"})
    with pytest.raises(TypeError, match="keys"):
        study.save(tmp_path / "y.moxi", keys={"subject": "who"})
    assert not (tmp_path / "y.moxi").exists() and not hasattr(mieco, "options")

    # A result's file has the study, and the result's own table.
    mieco.first_distances(dm, data=back, **named).save(tmp_path / "r.moxi", study=back)
    assert mieco.read_moxi(tmp_path / "r.moxi").matrix == "counts"  # (The first: the distances, or others, come after.)
    assert mieco.read_result(tmp_path / "r.moxi")["subject"].values == mieco.first_distances(dm, data=data, **named)["subject"].values


def test_the_first_matrix_is_used(tmp_path, cases_edge):
    """Of a file that names none; and a dataset makes one the default only where the caller named it."""
    first, named = mieco.read_moxi(cases_edge), mieco.read_moxi(cases_edge, matrix="whole")
    assert first.matrix == "part" and named.matrix == "whole"
    assert same(first.counts, mieco.read_moxi(cases_edge, matrix="part").counts)
    for study, want in ((first, "part"), (named, "whole")):
        study.save(tmp_path / "x.moxi")
        assert mieco.read_moxi(tmp_path / "x.moxi").matrix == want


def test_names_are_one_set_in_a_file(study, table, meta, taxonomy, tmp_path):
    """Axes, matrices, trees and classifications, whatever the letter case: the matrix has the name that it is given."""
    file = tmp_path / "x.moxi"
    for matrix in ("Features", "taxonomy", "PHYLOGENY", "pcoa"):
        named = Dataset(table, data=meta, taxonomy=taxonomy, tree=mieco.read_tree(TREE), matrix=matrix)
        assert named.matrix == matrix
        named.save(file)
        back = mieco.read_moxi(file)
        assert back.matrix == matrix and same(back.counts, study.counts)
        assert back.tree == study.tree and back.taxonomy.equals(study.taxonomy)
        # A result beside it, whose name can be taken too.
        ord = mieco.pcoa(mieco.bray(back))
        ord.save(file, study=back)
        assert mieco.read_result(file) == ord and same(mieco.read_moxi(file).counts, study.counts)
    # `samples` means the axis of the samples, in any letter case.
    assert Dataset(table, matrix="Samples").matrix == "Samples_1"


def test_attributes_of_any_name(data, tmp_path):
    """A user's own, with capitals and spaces and no namespace. (That a file keeps them: test_files.py, with R.)"""
    study = mieco.read_moxi(data / "studies" / "named.moxi")
    assert study.samples == ["s1", "s2", "s3", "s4"] and study.matrix == "matrix"
    study.save(tmp_path / "again.moxi")
    assert same(mieco.read_moxi(tmp_path / "again.moxi").counts, study.counts)
    mieco.bray(study).save(tmp_path / "bray.moxi", study=study)
    assert mieco.read_result(tmp_path / "bray.moxi") == mieco.bray(study)


def test_negative_controls(visits):
    table, data = visits
    what = ["negative control", "sample", "sample", "Other", "negative control", "sample", None, "sample"]
    neg = pd.array([True, False, False, None, True, False, None, False], "boolean")
    data = data.assign(samp_category=what, neg=neg, conc=np.arange(1.0, 9))
    study = Dataset(table, data=data)
    want = mieco.decontam_not(table, neg="neg", data=data)
    got = mieco.decontam_not(study, neg="samp_category")
    assert same(got["p"].values, want["p"].values) and got.attrs["n_neg"] == 2
    assert mieco.decontam(study, conc="conc").attrs["test"] == "frequency"
    assert mieco.decontam(study, neg="samp_category").attrs["test"] == "prevalence"
    assert mieco.decontam(study, conc="conc", neg="samp_category").attrs["test"] == "combined"
    with pytest.raises(mieco.InputError, match="`neg` is required"):
        mieco.decontam_not(study, neg=None)


# Each family: the call, and the arguments that are columns of a study.
COLUMN = {"subjects": "who", "plots": "who", "states": "day", "time": "day", "batch": "run", "neg": "samp_category"}
CALLS = [
    (lambda x, d, a, m, **k: mieco.alpha_wilcoxon(a, "arm", data=d, **k), ["subjects"]),
    (lambda x, d, a, m, **k: mieco.alpha_ttest(a, "arm", data=d, **k), ["subjects"]),
    (lambda x, d, a, m, **k: mieco.da_wilcoxon(x, "arm", data=d, **k), ["subjects"]),
    (lambda x, d, a, m, **k: mieco.da_ttest(x, "arm", data=d, **k), ["subjects"]),
    (lambda x, d, a, m, **k: mieco.alpha_test(a, "wilcoxon", "arm", data=d, **k), ["subjects"]),
    (lambda x, d, a, m, **k: mieco.da_test(x, "da_ttest", "arm", data=d, **k), ["subjects"]),
    (lambda x, d, a, m, **k: mieco.da_sensitivity(x, "da_ttest", groups="arm", data=d, **k), ["subjects"]),
    (lambda x, d, a, m, **k: mieco.dysbiosis_score(m, "fixed", "u", data=d, **k), ["subjects"]),
    (lambda x, d, a, m, **k: mieco.rademu(x, groups="fixed", data=d, **k), ["subjects"]),
    (lambda x, d, a, m, **k: mieco.permanova(m, "~ fixed", data=d, permutations=9, **k), ["plots"]),
    (lambda x, d, a, m, **k: mieco.dist_test(m, "permanova", "fixed", data=d, permutations=9, **k), ["plots"]),
    (lambda x, d, a, m, **k: mieco.principal_response_curves(x, "fixed", data=d, permutations=9, **k), ["plots", "time"]),
    (lambda x, d, a, m, **k: mieco.nmit(x, data=d, **k), ["subjects"]),
    (lambda x, d, a, m, **k: mieco.ctf(x, data=d, n_axes=1, **k), ["subjects", "states"]),
    (lambda x, d, a, m, **k: mieco.first_distances(m, data=d, **k), ["subjects", "states"]),
    (lambda x, d, a, m, **k: mieco.first_differences(a, data=d, **k), ["subjects", "states"]),
    (lambda x, d, a, m, **k: mieco.volatility(a, data=d, **k), ["subjects", "states"]),
    (lambda x, d, a, m, **k: mieco.feature_volatility(x, data=d, seed=1, **k), ["subjects", "states"]),
    (lambda x, d, a, m, **k: mieco.subject_summary(a, data=d, measure="slope", **k), ["subjects", "states"]),
    (lambda x, d, a, m, **k: mieco.decontam(x, conc="conc", data=d, **k), ["batch", "neg"]),
    (lambda x, d, a, m, **k: mieco.decontam_not(x, data=d, **k), ["neg"]),
    (lambda x, d, a, m, **k: mieco.combat(x, data=d, norm="log", **k), ["batch"]),
    (lambda x, d, a, m, **k: mieco.combat_seq(x, data=d, **k), ["batch"]),
    (lambda x, d, a, m, **k: mieco.batch_correct(x, "combat_seq", data=d, **k), ["batch"]),
    (lambda x, d, a, m, **k: mieco.mmuphin(x, data=d, **k), ["batch"]),
    (lambda x, d, a, m, **k: mieco.conqur(x, data=d, **k), ["batch"]),
    (lambda x, d, a, m, **k: mieco.conqur_tune(x, data=d, **k), ["batch"]),
    (lambda x, d, a, m, **k: mieco.percentile_norm(x, groups="fixed", control="u", data=d, min_controls=2, **k), ["batch"]),
]


@pytest.fixture(scope="module")
def pairs():
    rng = np.random.default_rng(4)
    names = [f"S{k + 1}" for k in range(16)]
    table = pd.DataFrame(rng.negative_binomial(2, 2 / 32, (16, 8)), index=names, columns=[f"F{k + 1}" for k in range(8)])
    table.iloc[2, 3] = 0  # (Which ctf() needs.)
    data = pd.DataFrame(
        {
            "who": [f"p{k + 1}" for k in range(8)] * 2, "day": [0.0] * 8 + [7.0] * 8, "arm": ["x"] * 8 + ["y"] * 8, "fixed": ["u", "v"] * 8,
            "run": ["r1", "r1", "r2", "r2"] * 4, "conc": np.arange(1.0, 17), "samp_category": ["negative control", "sample", "sample", "negative control"] * 4,
        },
        index=names,
    )
    return table, data, Dataset(table, data=data), mieco.shannon(table), mieco.bray(table)


@pytest.mark.filterwarnings("ignore::mieco.MiecoWarning")
@pytest.mark.parametrize("which", range(len(CALLS)))
def test_every_family(which, pairs):
    """With a study, the columns are found by their names as in its tables; the record of the call is the same."""
    call, of = CALLS[which]
    table, data, study, alpha, dm = pairs
    named = {name: COLUMN[name] for name in of}
    want, got = call(table, data, alpha, dm, **named), call(table, study, alpha, dm, **named)
    assert repr(got) == repr(want)
    if want.history:  # (subject_summary()'s is a plain data frame.)
        assert got.history[-1]["args"] == want.history[-1]["args"] and not {"keys", "key_defaults"} & set(got.history[-1])
        for name in of:
            assert got.history[-1]["args"][name] == COLUMN[name]


def test_what_a_study_says_is_not_taken(pairs):
    table, data, study, alpha, dm = pairs
    plain = mieco.da_ttest(table, "arm", data=data)
    for got in (mieco.da_ttest(study, "arm"), mieco.da_ttest(study, "arm", subjects=None), mieco.da_test(study, "da_ttest", "arm")):
        assert same(got["p_value"].values, plain["p_value"].values)
    assert not same(mieco.da_ttest(study, "arm", subjects="who")["p_value"].values, plain["p_value"].values)
    # A form's check, and its state, with a study as the data.
    assert mieco.check("nmit", {"subjects": "who"}, study) == {"subjects": "who"}
    assert mieco.resolve("da_ttest", {"groups": "arm"}, study)["args"] == {"groups": "arm"}
    with pytest.raises(mieco.InputError, match="needs `subjects`.$"):
        mieco.check("nmit", {}, study)
    with pytest.raises(mieco.InputError, match='no column "nobody"'):
        mieco.check("nmit", {"subjects": "nobody"}, study)
    with pytest.raises(mieco.InputError, match="`subjects`"):
        mieco.check("nmit", {}, Dataset(table))


def test_zeros_beside_a_pseudocount(visits):
    """da_sensitivity() takes both when one is varied, and its check says the same."""
    table, data = visits
    args = {"test": "da_ttest", "groups": "arm"}
    for zeros, pseudocount, ok in (("mult", 0.5, False), (True, 0.5, True), ("mult", [0.5, 1.0], True), (["mult", "gbm"], [0.5, 1.0], True)):
        more = {"zeros": zeros, "pseudocount": pseudocount}
        if ok:
            res = mieco.da_sensitivity(table, "da_ttest", groups="arm", data=data, **more)
            assert res.history[-1]["fn"] == "da_sensitivity"
            assert mieco.check("da_sensitivity", {**args, **more}, data)["zeros"] is not None
        else:
            with pytest.raises(mieco.InputError):
                mieco.da_sensitivity(table, "da_ttest", groups="arm", data=data, **more)
            with pytest.raises(mieco.InputError, match="zeros"):
                mieco.check("da_sensitivity", {**args, **more}, data)
