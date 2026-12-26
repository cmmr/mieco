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
        assert "<table>" in page and mieco.read_result(tmp_path / "result.moxi").fn == action.fn
    else:
        assert result.type <= action.output[1] or result.type == action.output[1]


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


def test_differentials(made):
    d = q2.methods.ancombc(table=made["table"], metadata=made["metadata"], formula="~ diet + ph")[0].view(pd.DataFrame)
    want = mieco.ancombc(STUDY, "~ diet + ph").to_frame()
    want = want[want["covariate"] == "dietfibre"].set_index("feature")
    assert np.allclose(d["dietfibre: log_fc"], want["log_fc"].reindex(d.index), rtol=1e-12)
    assert "dietfibre: p_adjusted" in d and "ph: se" in d and d.index.name in ("id", "feature-id", "featureid", "#OTU ID")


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
