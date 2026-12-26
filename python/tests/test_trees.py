# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""The functions whose result is a tree, against files that R wrote (make_data.r)."""

import mieco
import pytest
from conftest import DATA


def same(result, name):
    a, b = result.node, mieco.read_result(DATA / f"tree-{name}.json").node
    assert a.names == b.names
    assert sorted(a.attrs) == sorted(b.attrs)
    for x, y in zip(a.values, b.values):
        assert x.type == y.type
        assert list(x.values) == list(y.values)
        assert list(x.attrs) == list(y.attrs)


@pytest.fixture
def tree():
    return mieco.read_result(DATA / "tree-given.json")


def test_read_tree(tmp_path):
    text = (DATA / "tree.nwk").read_text()
    a = mieco.read_tree(text)
    b = mieco.read_result(DATA / "tree.json")
    assert list(a.node.get("tip.label").values) == list(b.node.get("tip.label").values)
    for given in (DATA / "tree.nwk", str(DATA / "tree.nwk")):
        assert list(mieco.read_tree(given).node.get("edge.length").values) == list(b.node.get("edge.length").values)
    assert list(mieco.read_tree("(a_b:1,c:2);").node.get("tip.label").values) == ["a b", "c"]
    assert list(mieco.read_tree("(a_b:1,c:2);", underscores=True).node.get("tip.label").values) == ["a_b", "c"]
    with pytest.raises(mieco.Error, match="unbalanced parentheses"):
        mieco.read_tree("((a,b);")
    with pytest.raises(mieco.InputError) as e:
        mieco.read_tree(3)
    assert e.value.arg == "newick"


def test_root_midpoint(tree):
    same(mieco.root_midpoint(tree), "midpoint")
    same(mieco.root_midpoint(tree, edge_labels=True), "by_edge")


def test_prune_tree(tree):
    same(mieco.prune_tree(tree, ["OTU5", "OTU1", "OTU2"]), "pruned")
    same(mieco.prune_tree(tree, "OTU4", root="keep"), "kept")
    with pytest.raises(mieco.InputError, match="not in `tree`: 'x'"):
        mieco.prune_tree(tree, ["OTU1", "x"])


def test_the_tree_of_a_table():
    counts = [[1, 0, 2, 0, 4, 1, 1], [3, 1, 0, 2, 1, 0, 5]]
    tree = mieco.read_tree(DATA / "tree.nwk")
    pd = pytest.importorskip("pandas")
    table = pd.DataFrame(counts, columns=[f"OTU{i}" for i in range(1, 8)])
    assert mieco.faith(table, tree).values.shape == (2,)
    assert list(mieco.prune_tree(tree, table[["OTU1", "OTU6", "OTU7"]]).node.get("tip.label").values) == ["OTU1", "OTU6", "OTU7"]
