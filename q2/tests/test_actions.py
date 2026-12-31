# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Every action, on mieco's example study; and the conversions. In a QIIME 2 environment: pytest q2/tests"""

import sys
from pathlib import Path

import biom
import numpy as np
import pandas as pd
import pytest
import qiime2
import skbio
from qiime2.plugins import mieco as q2

import mieco
from q2_mieco import _actions, _convert

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "data-raw" / "bindings"))
import calls  # noqa: E402

STUDY = mieco.example()


def lineages():
    """The study's taxonomy as QIIME 2 has it: "d__Bacteria; p__Bacteroidota; ..."."""
    x = STUDY.taxonomy
    text = ["; ".join(f"{rank[0].lower()}__{'' if v is None or v != v else v}" for rank, v in row.items()) for _, row in x.iterrows()]
    return pd.DataFrame({"Taxon": text}, index=pd.Index(x.index, name="Feature ID"))


def artifacts():
    table = biom.Table(STUDY.counts.T, observation_ids=STUDY.features, sample_ids=STUDY.samples)
    data = STUDY.data.copy()
    data.index.name = "id"
    data = data.astype({c: object for c in data if data[c].dtype.kind not in "if"}).assign(blank=data["blank"].map({True: "yes", False: "no"}))
    data = data.astype({c: float for c in data if data[c].dtype.kind in "if"})
    data = data.where(data.notna(), None)
    tree = skbio.TreeNode.read([STUDY.tree.to_newick()])
    out = {
        "table": qiime2.Artifact.import_data("FeatureTable[Frequency]", table),
        "metadata": qiime2.Metadata(data),
        "tree": qiime2.Artifact.import_data("Phylogeny[Rooted]", tree),
        "taxonomy": qiime2.Artifact.import_data("FeatureData[Taxonomy]", lineages()),
    }
    out["dm"] = q2.methods.beta_div(table=out["table"], metric="bray")[0]
    out["x"] = q2.methods.alpha_div(table=out["table"], metric="shannon")[0]
    return out


@pytest.fixture(scope="module")
def made():
    return artifacts()


def given_to(action, made):
    """The call of data-raw/bindings/calls.py as the action takes it."""
    call = calls.call(action.fn)
    if call is None:
        return None
    out = {}
    for own, name in action.names.items():
        if own in made and own in action.views and (own in action.inputs or own == "metadata"):
            if action.required[own] or name in call:
                out[own] = made[own]
        elif name in call:
            v = call[name]
            view = action.views[own]
            out[own] = [v] if view is list and not isinstance(v, list) else float(v) if view is float else v
    if "taxonomy" in action.inputs and "feature_groups" in call:
        out["taxonomy"] = made["taxonomy"]
    if any(action.names[own] in call and isinstance(call[action.names[own]], str) for own in action.parameters) and "metadata" in action.parameters:
        out["metadata"] = made["metadata"]
    return out


@pytest.mark.parametrize("action", _actions.actions(), ids=lambda a: a.fn)
def test_every_action_runs(action, made, tmp_path):
    given = given_to(action, made)
    if given is None:
        pytest.skip(calls.NONE[action.fn])
    if action.fn == "decontam_not":
        pytest.skip("true and false have no type in QIIME 2's metadata")
    run = getattr(q2.visualizers if action.output is None else q2.methods, action.fn)
    result = run(**given)[0]
    if action.output is None:
        result.export_data(tmp_path)
        page = (tmp_path / "index.html").read_text(encoding="utf-8")
        # (What a figure is drawn of has no record of its function.)
        assert "<table>" in page and mieco.read_result(tmp_path / "result.moxi").fn == (None if action.drawn else action.fn)
    else:
        assert result.type <= action.output[1] or result.type == action.output[1]
        if str(result.type) == "FeatureData[MiecoDifferential]":
            result.view(qiime2.Metadata)
            q2.methods.to_differential(differentials=result)


# ---------------------------------------------------------------- the figures of a table

FIGURES = {
    "plot_abundance": dict(n_features=5, groups="diet", annotations=["site"], feature_groups="Phylum", clust="none"),
    "plot_composition": dict(groups="diet", feature_groups="Phylum", n_feature_groups=2, col=["Other=black"]),
    "plot_ternary": dict(parts=["a=Blautia", "a=Roseburia", "b=Bacteroides", "Other=Prevotella"], groups="diet", col=["fibre=blue", "control=red"], legend="none"),
    "plot_frequency": dict(features=["Bacteroides", "Blautia"], conc="dna"),
    "coda_dendrogram": dict(groups="diet", labels=3, limits=[-4.0, 4.0]),
}
AS_PYTHON = {
    "plot_abundance": dict(clust=False),
    "plot_composition": dict(col={"Other": "black"}),
    "plot_ternary": dict(parts={"a": ["Blautia", "Roseburia"], "b": "Bacteroides", "Other": "Prevotella"}, col={"fibre": "blue", "control": "red"}, legend=False),
}


def test_the_functions_that_draw_a_table_are_visualizers():
    drawn = {a.fn: a for a in _actions.actions() if a.drawn}
    assert set(drawn) == set(FIGURES) and all(a.output is None for a in drawn.values())
    assert {fn for fn, a in drawn.items() if "taxonomy" in a.inputs} == {"plot_abundance", "plot_composition"}
    assert "It has two modes: Samples mode" in q2.visualizers.plot_ternary.description


@pytest.mark.parametrize("fn", FIGURES)
def test_a_figure_and_its_table(fn, made, tmp_path):
    args = FIGURES[fn]
    given = {k: made[k] for k in ("table", "metadata")} | ({"taxonomy": made["taxonomy"]} if "feature_groups" in args else {})
    getattr(q2.visualizers, fn)(**given, **args, width=8.0, height=5.0)[0].export_data(tmp_path)
    study = mieco.Dataset(STUDY.counts, samples=STUDY.samples, features=STUDY.features, taxonomy=STUDY.taxonomy)
    want = mieco.call(fn, counts=study, data=STUDY.data, **{**args, **AS_PYTHON.get(fn, {})}, width=8, height=5)

    assert (tmp_path / "figure.svg").read_text(encoding="utf-8") == want.svg()
    assert (tmp_path / "figure.pdf").read_bytes()[:4] == b"%PDF" and (tmp_path / "figure.png").read_bytes()[1:4] == b"PNG"
    page = (tmp_path / "index.html").read_text(encoding="utf-8")
    assert f"<h1>{getattr(q2.visualizers, fn).name}</h1>" in page
    assert page.count("<svg") == 1 and all(f"href='figure.{f}'" in page for f in ("svg", "pdf", "png"))
    table = want.table.to_dict()
    text = pd.read_csv(tmp_path / "table.tsv", sep="\t")
    assert list(text.columns) == list(table) and "href='table.tsv'" in page and all(f"<th>{c}</th>" in page for c in table)
    for c in table:
        got, own = text[c], pd.Series(table[c])
        assert np.allclose(got, own.astype(float), rtol=1e-12, equal_nan=True) if got.dtype.kind in "if" else list(got.dropna().astype(str)) == list(own.dropna().astype(str))
    assert list(mieco.read_result(tmp_path / "result.moxi").to_dict()) == list(table)


def test_features_without_parts(made, tmp_path):
    """plot_ternary()'s other mode, whose three corners are groups; and "all" for a number of features."""
    q2.visualizers.plot_ternary(table=made["table"], metadata=made["metadata"], groups="visit", labels="all")[0].export_data(tmp_path)
    want = mieco.plot_ternary(STUDY, groups="visit", labels=True)
    assert (tmp_path / "figure.svg").read_text(encoding="utf-8") == want.svg()


def test_a_taxonomy(made):
    """Its ranks are the study's, and it has to have every feature of the table."""
    lines = made["taxonomy"].view(pd.Series)
    ranks = _convert.ranks(lines, STUDY.features)
    want = STUDY.taxonomy
    assert list(ranks.columns) == list(want.columns) and list(ranks.index) == STUDY.features
    assert ranks.astype(object).where(ranks.notna(), None).to_numpy().tolist() == want.astype(object).where(want.notna(), None).to_numpy().tolist()
    with pytest.raises(ValueError, match="lacks 1 of the table's features: Blautia"):
        _convert.ranks(lines.drop("Blautia"), STUDY.features)
    with pytest.raises(ValueError, match="feature_groups"):
        q2.visualizers.plot_composition(table=made["table"], feature_groups="Phylum")


def test_values_by_name():
    assert _convert.by_name(["a=x", "b=y=z"], False) == {"a": "x", "b": "y=z"}
    assert _convert.by_name(["a=x", "b=y", "a=z"], True) == {"a": ["x", "z"], "b": ["y"]}
    assert _convert.by_name(["a=x", "red"], False) == ["a=x", "red"]
    with pytest.raises(ValueError, match='"a" is named twice'):
        _convert.by_name(["a=x", "a=y"], False)


# ---------------------------------------------------------------- the same numbers as mieco's


def test_values_come_back_whole(made):
    dm = made["dm"].view(skbio.DistanceMatrix)
    want = mieco.bray(STUDY)
    assert list(dm.ids) == want.labels and np.array_equal(dm.data, want.to_square())
    x = made["x"].view(pd.Series)
    assert list(x.index) == STUDY.samples and np.allclose(x, mieco.shannon(STUDY).values, rtol=1e-15)

    ord = q2.methods.pcoa(dm=made["dm"])[0].view(skbio.OrdinationResults)
    want = mieco.pcoa(mieco.bray(STUDY))
    assert np.allclose(ord.samples.to_numpy(), np.asarray(want), rtol=1e-12) and list(ord.samples.index) == STUDY.samples
    assert np.allclose(ord.proportion_explained, want.attrs["prop"][:3] if not isinstance(want.attrs["prop"], dict) else list(want.attrs["prop"].values())[:3])

    rare = q2.methods.rarefy(table=made["table"], depth=[1000])[0].view(biom.Table)
    want = mieco.rarefy(STUDY, 1000)
    assert set(rare.sum("sample")) == {1000} and np.array_equal(rare.matrix_data.toarray(), np.asarray(want).T)

    faith = q2.methods.alpha_div(table=made["table"], metric="faith", tree=made["tree"])[0].view(pd.Series)
    assert np.allclose(faith, mieco.faith(STUDY).values, rtol=1e-12)


def test_differentials(made, tmp_path):
    a = q2.methods.ancombc(table=made["table"], metadata=made["metadata"], formula="~ diet + ph")[0]
    want = mieco.ancombc(STUDY, "~ diet + ph")
    frame = want.to_frame()
    assert str(a.type) == "FeatureData[MiecoDifferential]"
    pd.testing.assert_frame_equal(a.view(pd.DataFrame), frame)  # every column, in its own type
    back = a.view(mieco.Result)
    assert back.fn == "ancombc" and back.parts == want.parts and back.attrs["formula"] == want.attrs["formula"]

    # The artifact's own files, and what an artifact that is saved and read gives.
    a.export_data(tmp_path / "out")
    text = pd.read_csv(tmp_path / "out" / "differentials.tsv", sep="\t")
    assert list(text.columns) == list(frame.columns) and np.allclose(text["log_fc"], frame["log_fc"], rtol=1e-15)
    again = qiime2.Artifact.load(a.save(str(tmp_path / "da.qza")))
    pd.testing.assert_frame_equal(again.view(pd.DataFrame), frame)
    assert qiime2.Artifact.import_data("FeatureData[MiecoDifferential]", str(tmp_path / "out")).view(mieco.Result).fn == "ancombc"
    (tmp_path / "out" / "result.moxi").write_bytes(b"not a result")
    with pytest.raises(Exception, match="Not a result of mieco's"):
        qiime2.Artifact.import_data("FeatureData[MiecoDifferential]", str(tmp_path / "out"))


def test_differentials_as_qiime_2_has_them(made):
    a = q2.methods.ancombc(table=made["table"], metadata=made["metadata"], formula="~ diet + ph")[0]
    want = mieco.ancombc(STUDY, "~ diet + ph").to_frame()
    want = want[want["covariate"] == "dietfibre"].set_index("feature")
    d = a.view(qiime2.Metadata).to_dataframe()
    assert np.allclose(d["dietfibre: log_fc"], want["log_fc"].reindex(d.index), rtol=1e-12)
    assert list(d["dietfibre: reject"]) == [str(v).lower() for v in want["reject"].reindex(d.index)] and "ph: se" in d

    n = q2.methods.to_differential(differentials=a)[0]
    assert str(n.type) == "FeatureData[Differential]"
    n = n.view(pd.DataFrame)
    assert np.allclose(n["dietfibre: log_fc"], want["log_fc"].reindex(n.index), rtol=1e-12)
    assert list(n["dietfibre: reject"]) == [float(v) for v in want["reject"].reindex(n.index)]


@pytest.mark.parametrize("fn, args", [
    ("da_lm", dict(groups="site", pairwise=True)), ("da_lm", dict(formula="~ site + ph")), ("ancombc", dict(formula="~ diet + ph", split="site")), ("da_wilcoxon", dict(groups="diet")),
    ("lefse", dict(groups="diet")), ("indicator_species", dict(groups="site")), ("maaslin3", dict(formula="~ diet")), ("ancom", dict(groups="diet")),
])  # fmt: skip
def test_a_row_per_feature(fn, args):
    """by_feature() of tables of several shapes: nothing is lost but the columns that name the rows."""
    result = mieco.call(fn, counts=STUDY, data=STUDY.data, **args)
    x, wide = result.to_frame(), _convert.by_feature(result)
    assert wide.index.is_unique and list(wide.index) == list(dict.fromkeys(x["feature"]))
    qiime2.Metadata(wide)
    p = [c for c in wide if c.split(": ")[-1] == "p_adjusted"]
    assert p or fn in ("ancom",)
    if p:
        assert np.allclose(np.sort(wide[p].to_numpy(float).ravel())[: x["p_adjusted"].notna().sum()], np.sort(x["p_adjusted"].dropna()), rtol=1e-15)
    assert all(v.dtype == float for v in _convert.to_differential(result).values.T)


def test_a_table_is_not_made_dense(made, monkeypatch):
    seen = {}
    was = mieco.call
    monkeypatch.setattr(mieco, "call", lambda fn, **args: seen.setdefault("study", args["counts"]) and was(fn, **args))
    a = next(a for a in _actions.actions() if a.fn == "beta_div")
    from scipy.sparse import csr_matrix, issparse, random_array

    x = random_array((400, 12), density=0.05, rng=1, data_sampler=lambda size: np.arange(size) % 90 + 1.0)
    table = biom.Table(csr_matrix(x), [f"F{i}" for i in range(400)], [f"S{i}" for i in range(12)])
    dm = a.callable()(table=table, metric="bray")
    assert issparse(seen["study"].counts) and np.allclose(dm.data, mieco.bray(x.toarray().T).to_square())
    rare = next(a for a in _actions.actions() if a.fn == "rarefy").callable()(table=table, depth=[100])
    assert set(rare.sum("sample")) == {100}


def test_names_with_underscores(made, tmp_path):
    (tmp_path / "t.nwk").write_text("((a_1:1,b_2:2):0.5,c:3);")
    assert _convert.newick(tmp_path / "t.nwk")["tip.label"].values == ["a_1", "b_2", "c"]


def test_an_error_is_mieco_s(made):
    with pytest.raises(ValueError, match="'colour' is not one"):
        q2.visualizers.permanova(dm=made["dm"], metadata=made["metadata"], groups="colour")


def test_what_is_said_of_other_plugins():
    p = q2.methods.first_distances if hasattr(q2.methods, "first_distances") else q2.visualizers.first_distances
    assert "q2-longitudinal's first-distances" in p.description
    left = _actions.left_out()
    assert not set(left) & {"alpha_div", "beta_div", "rarefy", "pcoa", "permanova", "ancombc"}


def test_the_version_is_mieco_s():
    """q2/pyproject.toml has it by hand: DESCRIPTION's, as mieco's is."""
    import re

    text = (Path(__file__).resolve().parents[1] / "pyproject.toml").read_text(encoding="utf-8")
    assert re.search(r'^version = "(.*)"$', text, re.M)[1] == mieco.__version__
