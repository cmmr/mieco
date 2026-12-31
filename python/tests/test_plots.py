# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Figures: what the core lays out, its SVG, PDF and PNG, and matplotlib's drawing of it.

Marks are compared, not pictures: R's tests hold the same figure to what R draws
(tests/full/build/test-core_plots.r).
"""

import io
import re
import shutil
import struct
import subprocess
import sys
import warnings
import xml.etree.ElementTree as ET
import zlib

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
VISITS = {"who": [f"p{i // 4}" for i in range(N)], "day": [i % 4 for i in range(N)], "arm": ["a" if i // 4 % 2 else "b" for i in range(N)]}
SVG = "{http://www.w3.org/2000/svg}"


def figures():
    ord = mieco.pcoa(mieco.bray(X))
    yield "groups", ord.plot(groups="site", data=META, ellipses="data", hulls=True, spiders=True, fill=True)
    yield "numbers", ord.plot(groups="ph", data=META, legend="bottom", axes=[1, 3], las=1)
    yield "biplot", mieco.rda(X, "~ site + ph", META, norm="hellinger").plot(groups="site", data=META, col={"gut": "red", "oral": "#00FF0080", "skin": "blue"})
    yield "strips", mieco.pca(X, n_axes=1).plot(groups="site", data=META, ellipses="sd", spiders="median", hulls=True, width=5, height=4)
    yield "panels", mieco.pcoa(mieco.bray(X), data=META, split="arm").plot(groups="site", data=META, pch=[0, 2, 21], bg="gold", width=9, height=5)


def others():
    """The scatter plots that are not of an ordination."""
    da = mieco.da_wilcoxon(X, "arm", META)
    yield "volcano", da.plot("volcano", labels=4)
    yield "effect", mieco.da_ttest(X, "arm", META).plot("effect", width=5, height=4)
    yield "ma", mieco.limma(X, "arm", META).plot("ma", legend="bottom")
    yield "rank", da.plot("rank", labels=3)
    yield "volcanoes", mieco.da_lm(X, "arm", META, split="site").plot("volcano", width=9, height=4)
    yield "occurrence", mieco.abundance_classes(X).plot("occurrence")
    yield "classes", mieco.abundance_classes(X).plot("scatter")
    yield "neutral", mieco.neutral_model(X).plot()
    yield "decay", mieco.distance_decay(mieco.bray(X), np.column_stack([META["ph"], np.arange(N)])).plot()
    yield "variables", mieco.envfit(mieco.pcoa(mieco.bray(X)), META, permutations=9, seed=1).plot()
    yield "correlation", mieco.alpha_cor(mieco.shannon(X), "ph", META).plot("scatter")
    # Curves.
    yield "rarefaction", mieco.rarefaction_curve(X, ["observed"], n_depths=6, times=2).plot(groups="site", data=META, x_scale="sqrt")
    yield "extrapolation", mieco.hill_extrapolation(X[:3], n_bootstraps=3).plot()
    yield "accumulation", mieco.species_accumulation(X, groups="site", data=META).plot()
    yield "levels", mieco.species_accumulation(X, data=META, split="site").plot(width=9, height=4)
    yield "roc", mieco.random_forest(X, "site", META, n_trees=20).plot("roc")
    yield "path", mieco.coda_lasso(X[:, :6], "arm", META).plot("path")
    yield "volatility", mieco.volatility(mieco.shannon(X), states="day", subjects="who", groups="arm", data=VISITS).plot()
    yield "correlogram", mieco.mantel_correlogram(mieco.bray(X), mieco.euclidean(X), permutations=9).plot()
    # Boxes.
    div = mieco.shannon(X)
    yield "brackets", mieco.alpha_kruskal(div, "site", META, pairwise=True).plot(p_max=1)
    yield "letters", mieco.alpha_kruskal(div, "site", META, pairwise=True).plot(letters=True)
    yield "boxes", mieco.alpha_wilcoxon(div, "arm", META, split="site").plot(width=9, height=4)
    yield "changes", mieco.first_differences(mieco.shannon(X), states="day", subjects="who", data=VISITS).plot()
    yield "ratio", mieco.log_ratio(X, [1, 2, 3], [4, 5]).plot(groups="site", data=META)
    # Bars and histograms.
    dm = mieco.bray(X)
    yield "permutations", mieco.permanova(dm, "site", META, permutations=99).plot()
    yield "centroids", mieco.permdisp(dm, "site", META, permutations=9).plot("bar", col=["red", "gold", "teal"], names_arg=["one", "two", "three"][: len(set(META["site"]))])
    yield "levels' groups", mieco.mrpp(dm, "arm", META, permutations=99, split="site").plot("bar", width=9, height=4)
    yield "scores", mieco.decontam(X, neg=np.arange(N) < 5).plot("histogram")
    yield "importance", mieco.random_forest(X, "site", META, n_trees=20).plot("bar", n_features=5)
    yield "indicators", mieco.indicator_species(X, "arm", META, permutations=9).plot("bar")
    yield "ratios", mieco.stochasticity_ratio(X, "arm", META, n_draws=5).plot("bar")
    # Dot charts and forests.
    yield "forest", mieco.linda(X, "arm", META).plot("forest", n_features=8)
    yield "shifts", mieco.alpha_wilcoxon(div, "site", META, pairwise=True).plot("forest")
    yield "levels' pairs", mieco.alpha_wilcoxon(div, "arm", META, split="site").plot("forest")
    yield "levels' tests", mieco.permanova(dm, "arm", META, permutations=99, split="site").plot("dotchart")
    yield "contributions", mieco.simper(X, "site", META, permutations=0).plot(n_taxa=3)
    yield "pairs", mieco.assoc_pairs(mieco.rho_p(X), threshold=0).plot(n_pairs=6, col=["red", "gold"])
    yield "signature", mieco.coda_lasso(X[:, :6], "arm", META).plot("signature")
    # Heat maps.
    yield "distances", mieco.bray(X).plot(groups="site", data=META)
    yield "associations", mieco.rho_p(X).plot(col="viridis")
    yield "nested", mieco.nodf(X).plot()
    yield "patterns", mieco.zero_pattern(X).plot(n_patterns=6)
    yield "ratios of all", mieco.variation_array(X[:, :7]).plot(digits=1)
    yield "prevalence", mieco.core_features(X, groups="site", data=META).plot("groups")
    yield "limits", mieco.core_features(X).plot("detection", n_features=5)
    yield "confusion", mieco.random_forest(X, "site", META, n_trees=20).plot("heatmap")
    lineage = [f"P{j % 2};C{j % 3};G{j}" for j in range(X.shape[1])]
    clades = mieco.lefse(X * np.where((np.arange(N) % 2 == 0)[:, None], np.arange(1, X.shape[1] + 1), 1), np.resize(["a", "b"], N), taxonomy=lineage)
    yield "cladogram", clades.plot("tree")
    yield "phylogram", clades.plot("tree", layout="phylogram", labels=True, clade_labels=[1, 2])
    yield "tables", mieco.cross_assoc(X, X[:, :4] + 1).plot()
    # Diagrams.
    half = np.arange(N) % 2 == 0
    nets = [mieco.assoc_network(mieco.rho_p(X[k]), threshold=0.1) for k in (half, ~half)]
    yield "network", nets[0].plot("network", curved=True)
    yield "networks", mieco.assoc_network_compare(*nets).plot(width=9, height=5, legend="bottom")
    shared = mieco.shared_features(X, "site", META, prevalence=0.5)
    yield "sets", shared.plot("venn")
    yield "sets in proportion", shared.plot("venn", layout="proportional", weighted=True)
    yield "intersections", shared.plot("upset", order_by="degree")
    blocks = {"taxa": X + 1.0, "others": X[:, :5] * 2.0 + 1}
    yield "circle", mieco.diablo(blocks, "arm", META).plot("circos", cutoff=0.1)


FIGURES = dict(figures())
OTHERS = dict(others())
ALL = {**FIGURES, **OTHERS}


def numbers(text):
    return [float(v) for v in re.findall(r"-?\d+\.?\d*", text)]


def svg_marks(fig):
    """The marks of the SVG: the texts with where each is anchored, and the symbols' centres, in points from the top left."""
    root = ET.fromstring(fig.svg())
    texts, points = [], []
    marks = [m for m in fig.marks + [m for p in fig.panels for m in p["marks"]]]
    groups = [g for g in root.iter(SVG + "g") if g.get("class") != "panel"]
    assert [g.get("class") for g in groups] == [m["role"] for m in marks]
    for g, m in zip(groups, marks):
        role = m["role"]
        for t in g.findall(SVG + "text"):
            if t.get("stroke"):
                continue  # a halo
            for part in [t] if t.get("x") else t.findall(SVG + "tspan"):
                if part.get("x") is None:  # a slanted part, or one below
                    continue
                x, y = float(part.get("x")), float(part.get("y"))
                if t.get("transform"):
                    a, b, turn = numbers(t.get("transform"))
                    turn = np.radians(turn)
                    x, y = a + x * np.cos(turn) - y * np.sin(turn), b + x * np.sin(turn) + y * np.cos(turn)
                texts.append((role + " ticks" * (m["type"] == "axis"), "".join(part.itertext()), round(x, 1), round(y, 1)))
        if m["type"] == "points":
            for p in g.findall(SVG + "path"):
                v = np.array([float(a) for a in re.findall(r"[MLA ,]?(-?\d+\.?\d*)", re.sub(r"A[^A-Z]*? 0 1 0 ", "L", p.get("d")))]).reshape(-1, 2)
                points.append((role, *(v.min(0) + v.max(0)) / 2))
    return root, texts, points


@pytest.mark.parametrize("name", ALL)
def test_a_figure_is_a_plain_node_and_its_svg(name, tmp_path):
    fig = ALL[name]
    assert fig.node.classes == ["mieco_figure"]
    marks = fig.marks + [m for p in fig.panels for m in p["marks"]]
    assert {p["log"] for p in fig.panels} <= {"", "x", "y", "xy"}
    kinds = {"points", "lines", "polygon", "rect", "segments", "text", "axis", "frame", "image"}
    assert {m["type"] for m in marks} <= kinds
    root, texts, points = svg_marks(fig)
    if name in FIGURES:
        assert sum(p[0] == "samples" for p in points) == sum(np.size(m["x"]) for m in marks if m["role"] == "samples") == N
    assert [float(v) for v in root.get("viewBox").split()] == [0, 0, 72 * fig.width, 72 * fig.height]
    # Text stays on the page.
    assert all(0 <= x <= 72 * fig.width and 0 <= y <= 72 * fig.height for _, _, x, y in texts)
    fig.save(tmp_path / "x.svg")
    assert (tmp_path / "x.svg").read_text(encoding="utf-8") == fig.svg() == fig._repr_svg_()


def png_parts(data):
    """The chunks of a PNG, once their sums are checked."""
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    at, out = 8, []
    while at < len(data):
        (n,), kind = struct.unpack(">L", data[at : at + 4]), data[at + 4 : at + 8]
        assert zlib.crc32(data[at + 4 : at + 8 + n]) == struct.unpack(">L", data[at + 8 + n : at + 12 + n])[0]
        out.append((kind.decode(), data[at + 8 : at + 8 + n]))
        at += 12 + n
    assert at == len(data) and out[0][0] == "IHDR" and out[-1] == ("IEND", b"")
    return out


@pytest.mark.parametrize("name", ALL)
def test_the_core_writes_pdf_and_png(name, tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, "matplotlib", None)  # Not by matplotlib.
    fig = ALL[name]
    for kind in ("svg", "pdf", "png"):
        fig.save(tmp_path / f"x.{kind}", dpi=40)
    # PDF: its objects are where its table says, and its text is the figure's.
    pdf = (tmp_path / "x.pdf").read_bytes()
    assert pdf == fig.pdf() and pdf.startswith(b"%PDF-1.4\n") and pdf.endswith(b"%%EOF\n")
    xref = int(re.search(rb"startxref\n(\d+)\n", pdf).group(1))
    rows = pdf[xref:].split(b"\n")
    assert rows[0] == b"xref"
    n = int(rows[1].split()[1])
    assert all(pdf[int(rows[2 + k][:10]) :].startswith(b"%d 0 obj\n" % k) for k in range(1, n))
    for m in re.finditer(rb"/FlateDecode /Length (\d+)>>\nstream\n", pdf):
        assert zlib.decompress(pdf[m.end() : m.end() + int(m.group(1))])
    assert "/MediaBox [0 0 %g %g ]" % (72 * fig.width, 72 * fig.height) in pdf.decode("latin-1")
    # PNG: of that size, with a picture in it.
    png = (tmp_path / "x.png").read_bytes()
    assert png == fig.png(dpi=40)
    parts = png_parts(png)
    width, height, bits, color = struct.unpack(">LLBB", parts[0][1][:10])
    assert (width, height, bits) == (40 * fig.width, 40 * fig.height, 8)
    rows = zlib.decompress(b"".join(data for kind, data in parts if kind == "IDAT"))
    assert len(rows) == height * (1 + width * {3: 1, 2: 3}[color]) and len(set(rows)) > 5


@pytest.mark.skipif(not shutil.which("pdftotext") or not shutil.which("pdftoppm"), reason="needs poppler-utils")
def test_others_read_the_pdf_and_png(tmp_path):
    fig = ALL["groups"]
    fig.save(tmp_path / "x.pdf")
    fig.save(tmp_path / "x.png", dpi=100)
    text = subprocess.run(["pdftotext", str(tmp_path / "x.pdf"), "-"], check=True, stdout=subprocess.PIPE).stdout.decode("utf-8")
    assert all(word in text for word in SITE[:3])
    done = subprocess.run(["pdftoppm", "-r", "100", str(tmp_path / "x.pdf"), str(tmp_path / "x")], check=True, stderr=subprocess.PIPE)
    assert not done.stderr
    if shutil.which("pngcheck"):
        subprocess.run(["pngcheck", "-q", str(tmp_path / "x.png")], check=True)


def test_saving_by_format_and_to_a_file(tmp_path):
    fig = ALL["groups"]
    fig.save(tmp_path / "x.dat", format="PDF")
    assert (tmp_path / "x.dat").read_bytes() == fig.pdf()
    out = io.BytesIO()
    fig.save(out, format="png", dpi=30)
    assert out.getvalue() == fig.png(30) and fig.png() == fig.png(dpi=150)
    for bad in ("x", 0.5, float("nan"), True, None):
        with pytest.raises(mieco.InputError, match="`dpi` must be a number") as e:
            fig.png(bad)
        assert e.value.arg == "dpi"
    with pytest.raises(mieco.InputError, match="pixels is too large"):
        fig.save(tmp_path / "big.png", dpi=6000)
    assert not (tmp_path / "big.png").exists()
    # Letters that the font lacks are named.
    odd = mieco.pcoa(mieco.bray(X)).plot(main="\u4e2d \u03b1")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        odd.save(tmp_path / "odd.svg")
    with pytest.warns(mieco.MiecoWarning, match="\u4e2d"):
        odd.save(tmp_path / "odd.pdf")


def test_matplotlib_saves_the_rest(tmp_path):
    pytest.importorskip("matplotlib")
    fig = ALL["groups"]
    fig.save(tmp_path / "x.eps")
    assert (tmp_path / "x.eps").read_bytes().startswith(b"%!PS")
    fig.save(tmp_path / "x.png", dpi=50, transparent=True)
    made = png_parts((tmp_path / "x.png").read_bytes())[0][1]
    assert struct.unpack(">LLBB", made[:10])[:2] == (350, 350) and (tmp_path / "x.png").read_bytes() != fig.png(50)


@pytest.mark.parametrize("name", ALL)
def test_matplotlib_draws_the_same_marks(name):
    pytest.importorskip("matplotlib")
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.collections import PathCollection
    from matplotlib.text import Text

    fig = ALL[name]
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
            said = re.sub(r"\$[_^]?\{?\\math\w+\{(\w+)\}+\$", r"\1", t.get_text())  # (parts slanted, or below)
            got.append((t.get_gid(), said, *points_of(t.get_transform().transform(t.get_position()))))
    want = [t for t in texts if not t[0].endswith(" ticks")]
    assert sorted(g[:2] for g in got) == sorted(w[:2] for w in want)
    for g, w in zip(sorted(got, key=lambda v: (v[0], v[1], round(v[2]))), sorted(want, key=lambda v: (v[0], v[1], round(v[2])))):
        # (A name beside a node is moved by its width, which the fonts here may have otherwise.)
        assert np.allclose(g[2:], w[2:], atol=2 if name.startswith("network") and g[0] == "labels" else 0.12), (g, w)

    # The tick labels, by where their middles are along the axis.
    named = sorted((t[1], round(t[2] if t[0] == "x-axis ticks" else t[3])) for t in texts if t not in want)
    drawn = [t for t in ticks if t.get_text()]
    assert sorted(t[0] for t in named) == sorted(t.get_text() for t in drawn)

    symbols = []
    for c in out.findobj(PathCollection):
        symbols += [points_of(c.get_offset_transform().transform(at)) for at in c.get_offsets()]
    assert len(symbols) == len(points)
    # (Each with the nearest; a triangle's box is not about its centre.)
    a, b = np.array(symbols).reshape(-1, 2), np.array([p[1:] for p in points]).reshape(-1, 2)
    if len(a):
        apart = np.abs(a[:, None] - b[None]).max(axis=2)
        assert max(apart.min(axis=0).max(), apart.min(axis=1).max()) < 1.1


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


def test_colours_mean_what_they_do_in_css_and_matplotlib():
    pytest.importorskip("matplotlib")
    from matplotlib.colors import CSS4_COLORS, to_hex

    ord = mieco.pcoa(mieco.bray(X))

    def drawn(**args):
        fig = ord.plot(**args)
        return next(m for m in fig.panels[0]["marks"] if m["role"] == "samples")["color"]

    for name, value in CSS4_COLORS.items():
        assert drawn(col=name) == value, name
    assert drawn(col="green") == "#008000"  # (R's is #00FF00.)
    for value in ("C1", "tab:blue", "k", (0.2, 0.4, 0.6), (1.0, 0.0, 0.0, 0.5)):
        assert drawn(col=value).lower() == to_hex(value, keep_alpha=True)[: 9 if len(value) == 4 else 7]
    assert set(drawn(groups="site", data=META, col=["C0", "g", "0.5"])) == {to_hex(c).upper() for c in ("C0", "g", "0.5")}
    assert ord.plot(col="gray", **{"col.main": "maroon"}).title


def test_arguments_that_are_wrong():
    ord = mieco.pcoa(mieco.bray(X))
    with pytest.raises(mieco.InputError, match="`axes` must be two different axis numbers from 1 to") as e:
        ord.plot(axes=[1, 99])
    assert e.value.arg == "axes"
    with pytest.raises(mieco.InputError, match="cannot draw a result of shannon"):
        mieco.shannon(X).plot("scatter")
    with pytest.raises(mieco.InputError, match="`col` must be colours"):
        ord.plot(groups="site", data=META, col="no such colour")
    with pytest.raises(mieco.InputError, match="`type` of a plot_scatter"):
        mieco._plot.plot(ord, "scatter", 7, 7, {"type": "l"})
    with pytest.raises(mieco.InputError, match="`log` is not for an ordination") as e:
        ord.plot(log="x")
    assert e.value.arg == "log"
    with pytest.raises(mieco.InputError, match="inches"):
        ord.plot(width=0)


# ---------------------------------------------------------------- the functions that draw what they make of a table


def drawn():
    study = mieco.example()
    yield "plot_abundance", mieco.plot_abundance(study, groups="diet", n_features=9, split="visit", width=9), (9, 37)
    yield "plot_composition", mieco.plot_composition(study, groups="diet", n_features=5, main="~ A", heatmap=True), (36 * 6, 4)
    yield "plot_ternary", mieco.plot_ternary(study, ["Bacteroides", "Faecalibacterium", "Blautia"], groups="diet", ellipses="conf"), (36, 6)
    yield "plot_frequency", mieco.plot_frequency(study, ["Bacteroides", "Blautia"], conc="dna", height=4), (72, 5)
    yield "coda_dendrogram", mieco.coda_dendrogram(study, groups="diet", type="mean"), (2 * 29, None)


def test_a_function_that_draws_a_table_gives_the_figure_and_the_table():
    pytest.importorskip("pandas")
    for name, fig, (rows, columns) in drawn():
        assert isinstance(fig, mieco.Figure), name
        assert fig.svg().startswith("<svg") and fig.png(dpi=30)[1:4] == b"PNG", name
        table = fig.table
        assert table.fn == name and ".figure" not in table.node.attrs, name
        frame = table.to_frame()
        assert len(frame) == rows and columns in (None, frame.shape[1]), (name, frame.shape)
    assert mieco.pcoa(mieco.bray(X)).plot().table is None


def test_what_they_draw_is_drawn_by_matplotlib_and_at_another_size():
    pytest.importorskip("matplotlib")
    from matplotlib.figure import Figure as Canvas

    for name, fig, _ in drawn():
        assert fig.draw().axes, name
        fig.draw(Canvas(figsize=(5, 6)))


def test_their_arguments():
    study = mieco.example()
    fig = mieco.plot_ternary(study, ["Bacteroides", "Faecalibacterium", "Blautia"], groups="diet", col={"control": "red", "fibre": (0, 0, 1)}, width=5, height=4)
    assert (fig.width, fig.height) == (5, 4)
    assert "#FF0000" in fig.svg() and "#0000FF" in fig.svg()
    assert fig.svg() == mieco.call("plot_ternary", counts=study, parts=["Bacteroides", "Faecalibacterium", "Blautia"], groups="diet", col=["#FF0000", "blue"], width=5, height=4).svg()
    with pytest.raises(mieco.InputError, match="number of inches") as e:
        mieco.plot_composition(study, width=0)
    assert e.value.arg == "width"
    with pytest.raises(mieco.InputError, match="must be colours") as e:
        mieco.plot_composition(study, col=["no colour"] * 13)
    assert e.value.arg == "col"
    with pytest.raises(mieco.InputError) as e:
        mieco.plot_composition(study, groups="nope")
    assert e.value.arg == "groups"


def test_a_study_hands_over_its_metadata_and_taxonomy():
    pytest.importorskip("pandas")
    study = mieco.example()
    family = study.taxonomy["Family"].tolist()
    assert mieco.plot_composition(study, groups="diet", feature_groups="Family").svg() == mieco.plot_composition(study.to_frame(), "diet", study.data, family).svg()
    a = mieco.plot_abundance(study, annotations="visit", feature_groups="Family")
    assert a.svg() == mieco.plot_abundance(study.to_frame(), data=study.data, annotations="visit", feature_groups=family).svg()
    with pytest.raises(mieco.InputError, match="must name a rank of the taxonomy"):
        mieco.plot_abundance(study, feature_groups="nope")


def test_the_command_line_draws_the_same(tmp_path):
    import os
    import sysconfig

    program = os.path.join(sysconfig.get_path("scripts"), "mieco.exe" if os.name == "nt" else "mieco")
    if not os.path.exists(program):
        pytest.skip("built without it")
    study = mieco.example()
    study.save(tmp_path / "study.moxi")
    fig = mieco.plot_composition(study, groups="diet", n_features=5, main="A", width=8)
    subprocess.run([program, "plot_composition", "--counts", "study.moxi", "--groups", "diet", "--n_features", "5", "--main", "A", "--plot", "a.svg", "--plot.width", "8", "--result", "a.moxi"], cwd=tmp_path, check=True)
    assert (tmp_path / "a.svg").read_text(encoding="utf-8").strip() == fig.svg().strip()
    assert np.array_equal(mieco.read_result(tmp_path / "a.moxi")["proportions"].values, fig.table["proportions"].values)
