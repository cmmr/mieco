# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Figures: what the core lays out, its SVG, and matplotlib's drawing of it.

Marks are compared, not pictures: R's tests hold the same figure to what R draws
(tests/full/build/test-core_plots.r).
"""

import re
import xml.etree.ElementTree as ET

import numpy as np
import pytest

import mieco

N = 60
SITE = [("gut", "skin", "oral")[i % 3] for i in range(N)]
ARM = ["a" if i % 2 else "b" for i in range(N)]
META = {"site": SITE, "ph": [float(i * 7919 % 101) for i in range(N)], "arm": ARM}
X = 1 + (np.arange(N * 12) * 7919 % 101).reshape(N, 12) % 17
X[np.array(SITE) == "gut", :3] *= 4
X[np.array(SITE) == "skin", 4:7] *= 3
SVG = "{http://www.w3.org/2000/svg}"


def figures():
    ord = mieco.pcoa(mieco.bray(X))
    yield "groups", ord.plot(groups="site", data=META, ellipses="data", hulls=True, spiders=True, fill=True)
    yield "numbers", ord.plot(groups="ph", data=META, legend="bottom", axes=[1, 3], las=1)
    yield "biplot", mieco.rda(X, "~ site + ph", META, norm="hellinger").plot(groups="site", data=META, col={"gut": "red", "oral": "#00FF0080", "skin": "blue"})
    yield "strips", mieco.pca(X, n_axes=1).plot(groups="site", data=META, ellipses="sd", spiders="median", hulls=True, width=5, height=4)
    yield "panels", mieco.pcoa(mieco.bray(X), data=META, split="arm").plot(groups="site", data=META, pch=[0, 2, 21], bg="gold", width=9, height=5)


FIGURES = dict(figures())


def numbers(text):
    return [float(v) for v in re.findall(r"-?\d+\.?\d*", text)]


def svg_marks(fig):
    """The marks of the SVG: the texts with where each is anchored, and the symbols' centres, in points from the top left."""
    root = ET.fromstring(fig.svg())
    texts, points = [], []
    for g in root.iter(SVG + "g"):
        role = g.get("class")
        for t in g.findall(SVG + "text"):
            if t.get("stroke"):
                continue  # a halo
            for part in t.findall(SVG + "tspan") or [t]:
                turned = numbers(t.get("transform")) if t.get("transform") else [0, 0]
                x, y = float(part.get("x")), float(part.get("y"))
                if t.get("transform"):  # only ever by a right angle here
                    x, y = turned[0] + y, turned[1]
                texts.append((role, part.text, round(x, 1), round(y, 1)))
        if role in ("samples", "centroids") or (role == "legend" and g.find(SVG + "path") is not None):
            for p in g.findall(SVG + "path"):
                v = np.array([float(a) for a in re.findall(r"[MLA ,]?(-?\d+\.?\d*)", re.sub(r"A[^A-Z]*? 0 1 0 ", "L", p.get("d")))]).reshape(-1, 2)
                points.append((role, *(v.min(0) + v.max(0)) / 2))
    return root, texts, points


@pytest.mark.parametrize("name", FIGURES)
def test_a_figure_is_a_plain_node_and_its_svg(name, tmp_path):
    fig = FIGURES[name]
    assert fig.node.classes == ["mieco_figure"]
    marks = fig.marks + [m for p in fig.panels for m in p["marks"]]
    kinds = {"points", "lines", "polygon", "rect", "segments", "text", "axis", "frame"}
    assert {m["type"] for m in marks} <= kinds
    drawn = sum(np.size(m["x"]) for m in marks if m["role"] == "samples")
    root, texts, points = svg_marks(fig)
    assert sum(p[0] == "samples" for p in points) == drawn == N
    assert [float(v) for v in root.get("viewBox").split()] == [0, 0, 72 * fig.width, 72 * fig.height]
    # Text stays on the page.
    assert all(0 <= x <= 72 * fig.width and 0 <= y <= 72 * fig.height for _, _, x, y in texts)
    fig.save(tmp_path / "x.svg")
    assert (tmp_path / "x.svg").read_text(encoding="utf-8") == fig.svg() == fig._repr_svg_()


@pytest.mark.parametrize("name", FIGURES)
def test_matplotlib_draws_the_same_marks(name):
    pytest.importorskip("matplotlib")
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.collections import PathCollection
    from matplotlib.text import Text

    fig = FIGURES[name]
    fig = mieco.Figure(fig.node)  # Without its source it is drawn as laid out, whatever the fonts here.
    out = fig.draw()
    FigureCanvasAgg(out)
    out.draw_without_rendering()
    height, dpi = 72 * fig.height, out.dpi

    def points_of(at):  # in points from the top left
        return at[0] * 72 / dpi, height - at[1] * 72 / dpi

    _, texts, points = svg_marks(fig)
    ticks = [t for ax in out.axes for axis in (ax.xaxis, ax.yaxis) for t in axis.get_ticklabels()]
    got = []
    for t in out.findobj(Text):
        if t.get_text() and t.get_visible() and t not in ticks and t.get_gid():
            got.append((t.get_gid(), t.get_text(), *points_of(t.get_transform().transform(t.get_position()))))
    want = [t for t in texts if t[0] not in ("x-axis", "y-axis") or (name == "strips" and t[0] == "x-axis")]
    assert sorted(g[:2] for g in got) == sorted(w[:2] for w in want)
    for g, w in zip(sorted(got, key=lambda v: (v[0], v[1], round(v[2]))), sorted(want, key=lambda v: (v[0], v[1], round(v[2])))):
        assert np.allclose(g[2:], w[2:], atol=0.12), (g, w)

    # The tick labels, by where their middles are along the axis.
    named = sorted((t[1], round(t[2] if t[0] == "x-axis" else t[3])) for t in texts if t[0] in ("x-axis", "y-axis") and t not in want)
    drawn = [t for t in ticks if t.get_text()]
    assert sorted(t[0] for t in named) == sorted(t.get_text() for t in drawn)

    symbols = []
    for c in out.findobj(PathCollection):
        symbols += [points_of(c.get_offset_transform().transform(at)) for at in c.get_offsets()]
    assert len(symbols) == len(points)
    # (A triangle's box is not about its centre.)
    a, b = np.array(sorted(symbols)), np.array(sorted(p[1:] for p in points))
    assert np.abs(a - b).max() < 1.1


def test_drawing_measures_with_the_fonts_there_are(monkeypatch):
    pytest.importorskip("matplotlib")
    from mieco import _plot

    ord = mieco.pcoa(mieco.bray(X))
    fig = ord.plot(groups="site", data=META, las=1)
    monkeypatch.setattr(_plot, "same_widths", lambda: None)
    seen = []
    replay = _plot.Replay.panel
    monkeypatch.setattr(_plot.Replay, "panel", lambda self, p: (seen.append(p["margins"]), replay(self, p)))
    fig.draw()
    assert not np.allclose(seen[0], fig.panels[0]["margins"]) and np.allclose(seen[0], fig.panels[0]["margins"], atol=0.5)   # (inches: the fonts of the machine)

    def fails(text, size, font):
        raise ZeroDivisionError("no fonts")

    monkeypatch.setattr(_plot, "measure", fails)
    with pytest.raises(ZeroDivisionError, match="no fonts"):
        fig.draw()


def test_arguments_that_are_wrong():
    ord = mieco.pcoa(mieco.bray(X))
    with pytest.raises(mieco.InputError, match="`axes` must be two different axis numbers from 1 to") as e:
        ord.plot(axes=[1, 99])
    assert e.value.arg == "axes"
    with pytest.raises(mieco.InputError, match="cannot draw a result of shannon"):
        mieco.shannon(X).plot("scatter")
    with pytest.raises(mieco.InputError, match="`col` must be colours"):
        ord.plot(groups="site", data=META, col="no such colour")
    with pytest.raises(mieco.NotNativeError):
        mieco.shannon(X)  # (There is a plot of a test of it, which only R draws.)
        mieco.alpha_kruskal(mieco.shannon(X), "site", META).plot()
    with pytest.raises(mieco.InputError, match="inches"):
        ord.plot(width=0)
