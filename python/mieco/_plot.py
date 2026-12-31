# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Figures: what the core lays out, as SVG, PDF or PNG, or drawn by matplotlib.

plans/core_plots.md describes the node: a page with panels, each with marks in
the data's coordinates or in inches. R draws the same node with base graphics.
The core writes the three formats itself; matplotlib is needed only by
``Figure.draw()`` and to save with its options or in its other formats.
"""

import math
import numbers
import os
import re
from typing import Optional

import numpy as np

from . import _convert, _core
from ._call import finish, run_core, warn
from ._errors import Error, InputError
from ._node import Node, named_list, strings
from ._result import Dataset, Result

# Fonts with the widths that the core measures with (figure_widths.c).
SAME_WIDTHS = ("Arimo", "Liberation Sans", "Arial", "Helvetica", "Nimbus Sans")

MAPPINGS = ("col",)  # Arguments that can be a dict: a value by group.
FORMATS = ("svg", "pdf", "png")  # Those that the core writes.
COLORS = ("col", "bg", "border")  # And col.main, col.lab, ...: colours.


def plot(result, type, width, height, args):
    plots = result.plots
    type = type or (plots[0] if plots else None)
    if type is None or type not in plots:
        has = f"which has {', '.join(plots)}" if plots else "which has no plot"
        raise InputError(f"plot_{type}() cannot draw a result of {result.fn}(), {has}.", arg="type")
    page(width, height)
    nodes = {name: argument(name, value) for name, value in args.items()}
    return Figure(layout(result.node, type, nodes, width, height), (result.node, type, nodes))


def page(width, height):
    """The size of a page, checked."""
    for name, value in (("width", width), ("height", height)):
        if not isinstance(value, (int, float)) or not 0 < value < 1000:
            raise InputError(f"`{name}` must be a number of inches above 0.", arg=name)
    return width, height


def drawn(node, fn, size):
    """The figure of a function that draws what it makes of a table: what it returns says how (core/call_drawn.h)."""
    own = node.attrs.pop(".figure")
    args = own.get("args")
    source = (own.get("x"), own.get("type").values[0], dict(zip(args.names or [], args.values)))
    return Figure(layout(*source, *size), source, Result(node, fn))


def argument(name, value):
    if isinstance(value, Dataset):  # (Nested in the call, where the core looks for none.)
        value = value.data
        if value is None:
            raise InputError("The study has no metadata.", arg=name)
    if name == "data":
        return _convert.argument(name, value, _convert.metadata)
    if name in COLORS or name.startswith("col."):
        value = {key: color(v) for key, v in value.items()} if isinstance(value, dict) else colors(value)
    if name in MAPPINGS and isinstance(value, dict):
        return Node("string", list(value.values()), {"names": strings(value)})
    if name == "arrows":
        return _convert.argument(name, value, lambda x: _convert.matrix(x)[0])
    return _convert.argument(name, value)


def colors(value):
    if isinstance(value, (list, tuple)) and not is_rgb(value):
        return [color(v) for v in value]
    return color(value)


def is_rgb(value):
    return isinstance(value, tuple) and len(value) in (3, 4) and all(isinstance(v, (int, float)) for v in value)


def color(value):
    """A colour for the core, which has CSS's names, as matplotlib does (and not R's: "green" is #008000).

    matplotlib's other ways to write one ("C0", "tab:blue", "k", a tuple) are made hexadecimal by it.
    """
    if isinstance(value, str) and value.lower() == "none":
        return "transparent"
    if is_rgb(value) or isinstance(value, str) and (len(value) == 1 or not value.isalpha()) and value[:1] not in ("#", "-"):
        try:
            from matplotlib.colors import to_hex

            return to_hex(value, keep_alpha=True)
        except ValueError:
            pass
        except ImportError:  # (A tuple is no colour to the core.)
            if is_rgb(value) and all(0 <= v <= 1 for v in value):
                return "#" + "".join("%02x" % round(v * 255) for v in value)
    return value


def layout(x, type, args, width, height, measure=False):
    device = {"width": double(width), "height": double(height), "measure": Node("logical", np.array([measure], np.int32))}
    return core(".plot", {"x": x, "type": strings([type]), "args": named_list(args), "device": named_list(device)})


def double(x):
    return Node("double", np.array([x], np.float64))


def core(fn, args):
    return finish(fn, run_core(fn, args))


class Figure:
    """A plot, laid out for a page of ``width`` by ``height`` inches.

    ``node`` is all that it draws (:class:`mieco.Node`): a list of panels with
    their marks, which :attr:`panels` and :attr:`marks` give as dicts. mieco itself
    writes it as SVG (:meth:`svg`, and what a notebook shows), PDF (:meth:`pdf`) and
    PNG (:meth:`png`), and matplotlib can draw it (:meth:`draw`).
    """

    __slots__ = ("node", "_source", "_table")

    def __init__(self, node, source=None, table=None):
        self.node = node
        self._source = source  # What it is a plot of, to lay it out again.
        self._table = table

    @property
    def table(self) -> Optional[Result]:
        """What a function that draws a table returns in R (``plot_composition()``): a :class:`mieco.Result`.

        None for the plot of a result (:meth:`mieco.Result.plot`).
        """
        return self._table

    @property
    def width(self):
        return float(self.node.get("width").values[0])

    @property
    def height(self):
        return float(self.node.get("height").values[0])

    @property
    def title(self):
        return self.node.get("title").values[0]

    @property
    def panels(self):
        """The panels: dicts with their name, cell, margins, window and marks."""
        return [fields(p) for p in self.node.get("panels").values]

    @property
    def marks(self):
        """The marks of the page itself (the title and legend of several panels)."""
        return [fields(m) for m in self.node.get("marks").values]

    def __repr__(self):
        n = len(self.node.get("panels"))
        return f"<mieco.Figure {self.width:g} x {self.height:g} inches{f', {n} panels' if n > 1 else ''}: {self.title!r}>"

    def svg(self):
        """The figure as the text of an SVG file."""
        return core(".svg", {"figure": self.node}).values[0]

    def pdf(self):
        """The figure as the bytes of a PDF file, whose text is text in a font that is in the file."""
        return self._file("pdf")

    def png(self, dpi=150):
        """The figure as the bytes of a PNG file of ``dpi`` pixels to the inch."""
        return self._file("png", dpi)

    def _file(self, format, dpi=150):
        if isinstance(dpi, bool) or not isinstance(dpi, numbers.Real):
            raise InputError("`dpi` must be a number of at least 1.", arg="dpi")
        made = core(".figure_file", {"figure": self.node, "format": strings([format]), "dpi": double(dpi)})
        lacks = made.get("lacks")
        if lacks is not None:
            warn(
                f"The font of mieco's PDF and PNG files lacks some letters of the figure ({lacks.values[0]}): they are boxes there, "
                "or left out. An .svg file has them, in the fonts of whatever shows it, and .draw().savefig() in matplotlib's."
            )
        return made.get("bytes").values.astype(np.uint8).tobytes()

    def _repr_svg_(self):
        return self.svg()

    def save(self, path, format=None, dpi=150, **options):
        """Write it to ``path``, the name of a file or a file open for bytes.

        ``format`` is by default what the name ends in. mieco itself writes "svg",
        "pdf" and "png" (of ``dpi`` pixels to the inch): the files that its command
        line writes. For another format, or with ``options``, matplotlib draws it:
        ``savefig(path, format=format, dpi=dpi, **options)``.
        """
        to_file = hasattr(path, "write")
        kind = str(format or ("" if to_file else os.path.splitext(os.fspath(path))[1][1:])).lower()
        if options or kind not in FORMATS:
            self.draw().savefig(path, format=format, dpi=dpi, **options)
            return
        data = self._file(kind, dpi)
        if to_file:
            path.write(data)
        else:
            with open(path, "wb") as file:
                file.write(data)

    def draw(self, figure=None):
        """Draw it with matplotlib, on a new figure or on ``figure`` (or a subfigure), and return that.

        Each panel is an Axes in the data's coordinates, to which more can be added.
        """
        try:
            import matplotlib
        except ImportError:
            raise Error("Drawing a figure needs matplotlib: pip install matplotlib. (Saving it as .svg, .pdf or .png doesn't.)") from None
        from matplotlib.figure import Figure as Canvas

        font = same_widths()
        size = (self.width, self.height)
        if figure is None:
            figure = Canvas(figsize=size)
        else:
            box = figure.bbox.width / figure.dpi, figure.bbox.height / figure.dpi
            size = box if self._source else size
        node = self.node
        if self._source and (font is None or size != (self.width, self.height)):
            if font is None:
                _core.set_measure(measure)
            node = layout(*self._source, *size, measure=font is None)
        with matplotlib.rc_context({"font.family": [font or "sans-serif"], "axes.unicode_minus": False, "text.parse_math": False}):
            Replay(figure, fields(node)).draw()
        return figure


def fields(node):
    """A list node as a dict: one value for one of all, else arrays, lists of text, or dicts."""
    out = {}
    for name, v in zip(node.names, node.values):
        if name == "value":  # (What R's function returns, a table: not drawn.)
            continue
        if v.type == "list":
            out[name] = [fields(x) for x in v.values]
        elif len(v) == 1:
            x = v.values[0]
            out[name] = x.item() if isinstance(x, np.generic) else x
        else:
            out[name] = v.values
    return out


# ---------------------------------------------------------------- text


def same_widths():
    """The first of SAME_WIDTHS that matplotlib finds, or None."""
    from matplotlib import font_manager

    has = {f.name for f in font_manager.fontManager.ttflist}
    return next((name for name in SAME_WIDTHS if name in has), None)


def measure(text, size, font):
    """The widths, in inches, that matplotlib gives ``text`` in its own font: of the widest line."""
    from matplotlib.font_manager import FontProperties
    from matplotlib.textpath import text_to_path

    prop = FontProperties(weight="bold" if font in (2, 4) else "normal", style="italic" if font >= 3 else "normal", size=12 * size)
    return [max(text_to_path.get_text_width_height_descent(line or " ", prop, False)[0] if line else 0 for line in s.split("\n")) / 72 for s in text]


# ---------------------------------------------------------------- the replay

# Symbols as the core draws them (figure_svg.c): parts, in units of the radius of
# its circle, 0.225 of the size of type.
SHAPES = (
    ["s", "c", "u", "P", "x", "D", "v", "sx", "xP", "PD", "cp", "nm", "ps", "cx", "ts"]
    + ["s", "c", "u", "d", "c", "o"]
    + ["c", "q", "e", "u", "v"]
)
R2, Q, E, U, V, W = 2**0.5, 0.8862, 1.2533, 1.5551, 1.3468, 0.7776
CLOSED = {
    "s": [(-1, -1), (1, -1), (1, 1), (-1, 1)],
    "q": [(-Q, -Q), (Q, -Q), (Q, Q), (-Q, Q)],
    "d": [(-1, 0), (0, 1), (1, 0), (0, -1)],
    "D": [(-R2, 0), (0, R2), (R2, 0), (0, -R2)],
    "e": [(-E, 0), (0, E), (E, 0), (0, -E)],
    "u": [(0, U), (V, -W), (-V, -W)],
    "v": [(0, -U), (V, W), (-V, W)],
    "n": [(0, -U), (V, 1.5 * W), (-V, 1.5 * W)],
    "m": [(0, U), (V, -1.5 * W), (-V, -1.5 * W)],
    "t": [(0, 1), (1, -1), (-1, -1)],
}
STROKES = {
    "x": [(-1, -1), (1, 1), (-1, 1), (1, -1)],
    "p": [(-1, 0), (1, 0), (0, -1), (0, 1)],
    "P": [(-R2, 0), (R2, 0), (0, -R2), (0, R2)],
}
DASHES = {"dashed": (4, 4), "dotted": (1, 3), "dotdash": (1, 3, 4, 3), "longdash": (7, 3), "twodash": (2, 2, 6, 2)}


def symbol(shape):
    from matplotlib.path import Path

    parts = []
    for c in SHAPES[shape]:
        if c in "co":
            r = 1 if c == "c" else 2 / 3
            circle = Path.unit_circle()
            parts.append(Path(circle.vertices * r, circle.codes))
        elif c in CLOSED:
            v = CLOSED[c]
            parts.append(Path([*v, v[0]], [Path.MOVETO] + [Path.LINETO] * (len(v) - 1) + [Path.CLOSEPOLY]))
        else:
            parts.append(Path(STROKES[c], [Path.MOVETO, Path.LINETO] * 2))
    return Path.make_compound_path(*parts)


def marked_up(s):
    """Text whose parts are written _{below}, ^{above} and *slanted*, for matplotlib."""
    s = re.sub(r"([_^])\{([^}]*)\}", r"$\1{\\mathregular{\2}}$", s.replace("$", r"\$"))
    return re.sub(r"\*([^*]+)\*", r"$\\mathit{\1}$", s)


def each(x, n):
    """The values of a style, one for each of n items."""
    v = [x] if x is None or isinstance(x, (str, int, float)) else list(x)
    return [v[k % len(v)] for k in range(n)] if v else [None] * n


def listed(x):
    return np.atleast_1d(np.asarray(x, float))


class Replay:
    """Draws the figure ``fig`` (:func:`fields`) on a matplotlib figure."""

    def __init__(self, figure, fig):
        self.figure, self.fig, self.order = figure, fig, 0

    def draw(self):
        fig = self.fig
        if fig["background"] is not None:
            self.figure.patch.set_facecolor(fig["background"])
        self.scale, self.cell, self.ax = 1.0, (0.0, 0.0), None
        for m in fig["marks"]:
            self.mark(m)
        for p in fig["panels"]:
            self.panel(p)

    def panel(self, p):
        w, h = self.fig["width"], self.fig["height"]
        x0, y0, x1, y1 = p["cell"] * np.array([w, h, w, h])
        bottom, left, top, right = p["margins"]
        ax = self.figure.add_axes([(x0 + left) / w, (y0 + bottom) / h, (x1 - x0 - left - right) / w, (y1 - y0 - bottom - top) / h])
        self.log = p["log"]
        if "x" in self.log:
            ax.set_xscale("log")
        if "y" in self.log:
            ax.set_yscale("log")
        ax.minorticks_off()
        ax.set_xlim(p["window"][0], p["window"][1])
        ax.set_ylim(p["window"][2], p["window"][3])
        ax.set_facecolor("none")
        ax.set_gid(p["name"] or None)
        ax.set_xticks([])
        ax.set_yticks([])
        for side in ax.spines.values():
            side.set_visible(False)
        self.scale, self.cell, self.ax = p["text_size"], (x0, y0), ax
        for m in p["marks"]:
            self.mark(m)

    def mark(self, m):
        self.order += 1
        getattr(self, m["type"])(m)

    # Where a mark is: matplotlib's transform, and its numbers in that.
    def place(self, m, *names):
        if m["units"] == "data":
            return self.ax.transData, [listed(m[name]) for name in names]
        w, h = self.fig["width"], self.fig["height"]
        at = {"x": (self.cell[0], w), "y": (self.cell[1], h)}
        return self.figure.transFigure if hasattr(self.figure, "transFigure") else self.figure.transSubfigure, [
            (listed(m[name]) + at[name[0]][0]) / at[name[0]][1] for name in names
        ]

    def add(self, m, artist):
        artist.set_gid(m["role"])
        artist.set_zorder(self.order)
        artist.set_clip_on(bool(m["clip"]))
        if m["clip"]:
            artist.set_clip_path(self.ax.patch)
        return artist

    def owner(self):
        return self.ax if self.ax is not None else self.figure

    def add_collection(self, m, collection, transform):
        """At its own size, whatever the axes'."""
        if self.ax is not None:
            self.ax.add_collection(collection, autolim=False)
        else:
            self.figure.add_artist(collection)
        self.add(m, collection)

    def lines_style(self, m, n):
        widths = [0.75 * w for w in each(m.get("width", 1), n)]
        dashes = [(0, [v * 1.0 for v in DASHES[d]]) if d in DASHES else "solid" for d in each(m.get("dash"), n)]
        return {"colors": [c or "none" for c in each(m.get("color"), n)], "linewidths": widths, "linestyles": dashes, "capstyle": m.get("cap", "round")}

    def points(self, m):
        from matplotlib.collections import PathCollection
        from matplotlib.transforms import Affine2D

        transform, (x, y) = self.place(m, "x", "y")
        n = len(x)
        shapes, sizes = [int(s) if s is not None and np.isfinite(s) else None for s in each(m["shape"], n)], each(m["size"], n)
        colors, fills, widths = each(m.get("color"), n), each(m.get("fill"), n), each(m.get("width", 1), n)
        em = self.fig["pointsize"] * self.scale
        for shape in dict.fromkeys(shapes):
            k = [i for i in range(n) if shapes[i] == shape and np.isfinite(x[i]) and np.isfinite(y[i])]
            if shape is None or not k or 25 < shape < 32 or shape < 0:
                continue
            if shape >= 32:
                for i in k:
                    self.string(m, chr(shape), x[i], y[i], transform, sizes[i], 1, colors[i], 0.5, 0.5, 0)
                continue
            none = [(0, 0, 0, 0)] * len(k)
            color = [colors[i] or (0, 0, 0, 0) for i in k]
            face = none if shape < 15 else color if shape < 21 else [fills[i] or (0, 0, 0, 0) for i in k]
            out = PathCollection(
                [symbol(shape)],
                sizes=[(0.225 * em * sizes[i]) ** 2 for i in k],  # A path of size s is s ** 0.5 points to the unit.
                facecolors=face,
                edgecolors=none if 15 <= shape <= 18 else color,
                linewidths=[0.75 * widths[i] for i in k],
                offsets=np.column_stack([x[k], y[k]]),
                offset_transform=transform,
                transform=Affine2D(),
            )
            self.add_collection(m, out, transform)

    def lines(self, m):
        from matplotlib.lines import Line2D

        transform, (x, y) = self.place(m, "x", "y")
        style = self.lines_style(m, 1)
        self.owner().add_artist(
            self.add(m, Line2D(x, y, transform=transform, color=style["colors"][0], lw=style["linewidths"][0], ls=style["linestyles"][0], solid_capstyle=style["capstyle"]))
        )

    def polygon(self, m):
        from matplotlib.patches import PathPatch
        from matplotlib.path import Path

        transform, (x, y) = self.place(m, "x", "y")
        points, codes = [], []
        for run in np.split(np.arange(len(x)), np.flatnonzero(~np.isfinite(x + y))):
            run = [i for i in run if np.isfinite(x[i] + y[i])]
            if run:
                points += [(x[i], y[i]) for i in run] + [(x[run[0]], y[run[0]])]
                codes += [Path.MOVETO] + [Path.LINETO] * (len(run) - 1) + [Path.CLOSEPOLY]
        style = self.lines_style(m, 1)
        patch = PathPatch(
            Path(points, codes),
            transform=transform,
            facecolor=m.get("fill") or "none",
            edgecolor=style["colors"][0],
            lw=style["linewidths"][0],
            ls=style["linestyles"][0],
        )
        self.owner().add_artist(self.add(m, patch))

    def rect(self, m):
        transform, (x0, y0, x1, y1) = self.place(m, "x", "y", "x1", "y1")
        from matplotlib.collections import PolyCollection

        n = max(map(len, (x0, y0, x1, y1)))
        x0, y0, x1, y1 = (np.resize(v, n) for v in (x0, y0, x1, y1))
        style = self.lines_style(m, n)
        boxes = [[(a, b), (c, b), (c, d), (a, d)] for a, b, c, d in zip(x0, y0, x1, y1)]
        out = PolyCollection(
            boxes, facecolors=[f or "none" for f in each(m.get("fill"), n)], edgecolors=style["colors"], linewidths=style["linewidths"], transform=transform
        )
        self.add_collection(m, out, transform)

    def image(self, m):
        from matplotlib.collections import PolyCollection, QuadMesh
        from matplotlib.colors import to_rgba

        transform, (x, y) = self.place(m, "x", "y")
        nx, ny = len(x) - 1, len(y) - 1
        cells = listed(m["cells"])
        none = ~(cells >= 1)  # (A missing value of a whole number is far below 0.)
        colors = np.array([to_rgba(c) if c else (0, 0, 0, 0) for c in each(m["colors"], 1 if isinstance(m["colors"], str) else len(m["colors"]))])
        face = colors[np.where(none, 1, cells).astype(int) - 1]
        face[none] = 0
        if m.get("border"):
            boxes = [[(x[i], y[j]), (x[i + 1], y[j]), (x[i + 1], y[j + 1]), (x[i], y[j + 1])] for j in range(ny) for i in range(nx) if not none[i + nx * j]]
            out = PolyCollection(boxes, facecolors=face[~none], edgecolors=m["border"], linewidths=0.75 * m["width"], transform=transform)
        else:
            out = QuadMesh(np.dstack(np.meshgrid(x, y)), antialiased=False, facecolors=face, transform=transform)
        self.add_collection(m, out, transform)

    def segments(self, m):
        from matplotlib.collections import LineCollection

        transform, (x0, y0, x1, y1) = self.place(m, "x", "y", "x1", "y1")
        n = max(map(len, (x0, y0, x1, y1)))
        ends = [np.resize(v, n) for v in (x0, y0, x1, y1)]
        style = self.lines_style(m, n)
        self.add_collection(m, LineCollection([[(a, b), (c, d)] for a, b, c, d in zip(*ends)], transform=transform, **style), transform)
        if m.get("head"):
            # The head, in inches, at the angle that the arrow has on the page.
            to = self.window()
            a, b, c, d = to(ends[0], ends[1]) + to(ends[2], ends[3])
            style["linestyles"] = "solid"
            for end in (1, 2):
                if int(m["ends"]) & end:
                    x, y, px, py = (a, b, c, d) if end == 1 else (c, d, a, b)
                    back = np.arctan2(py - y, px - x)
                    wing = [
                        self.unwindow(x + m["head"] * np.cos(back + s * np.radians(m["head_angle"])), y + m["head"] * np.sin(back + s * np.radians(m["head_angle"])))
                        for s in (1, -1)
                    ]
                    tip = self.unwindow(x, y)
                    heads = [[(wing[0][0][i], wing[0][1][i]), (tip[0][i], tip[1][i]), (wing[1][0][i], wing[1][1][i])] for i in range(n)]
                    self.add_collection(m, LineCollection(heads, transform=self.ax.transData, **style), transform)

    # From the data to inches in the axes, and back.
    def window(self):
        inches = self.ax.transAxes.inverted()
        box = self.ax.get_position()
        size = np.array([box.width * self.fig["width"], box.height * self.fig["height"]])
        return lambda a, b: tuple((inches.transform(self.ax.transData.transform(np.column_stack([a, b]))) * size).T)

    def unwindow(self, a, b):
        box = self.ax.get_position()
        at = np.column_stack([a / (box.width * self.fig["width"]), b / (box.height * self.fig["height"])])
        return tuple(self.ax.transData.inverted().transform(self.ax.transAxes.transform(at)).T)

    def text(self, m):
        transform, (x, y) = self.place(m, "x", "y")
        labels = each(m["label"], max(len(x), 1 if isinstance(m["label"], str) else len(m["label"])))
        n = len(labels)
        x, y = np.resize(x, n), np.resize(y, n)
        size, font, color, h, v, angle = (each(m.get(k), n) for k in ("size", "font", "color", "h", "v", "angle"))
        for k in range(n):
            if labels[k] and np.isfinite(x[k]) and np.isfinite(y[k]):
                halo = (m["halo"], 72 * float(m["halo_width"][0] if np.ndim(m["halo_width"]) else m["halo_width"])) if m.get("halo") else None
                label = marked_up(labels[k]) if m.get("markup") else labels[k]
                self.string(m, label, x[k], y[k], transform, size[k], font[k], color[k], h[k], v[k], angle[k], halo)

    def string(self, m, s, x, y, transform, size, font, color, h, v, angle, halo=None):
        """Lines of text, each placed by its baseline as the core has it, so that no other metrics of the font count."""
        from matplotlib import patheffects
        from matplotlib.transforms import ScaledTranslation

        em = size * self.scale * self.fig["pointsize"]
        cap, leading = 1409 / 2048 * em, 1.2 * em
        rows = s.split("\n")
        v = 0.5 if v is None or math.isnan(v) else v
        turn = math.radians(angle)
        for k, row in enumerate(rows):
            up = (len(rows) - 1 - k) * leading - v * (cap + (len(rows) - 1) * leading)
            # (matplotlib has the beginning, the middle or the end of a line at a place. One that has
            # another part of it there, as a name beside a node, is moved by its width.)
            anchor = 0 if h <= 0.25 else 1 if h > 0.75 else 0.5
            along = 0 if h == anchor or m.get("markup") else 72 * (anchor - h) * measure([row], em / 12, font)[0]
            shift = ScaledTranslation((along * math.cos(turn) - up * math.sin(turn)) / 72, (along * math.sin(turn) + up * math.cos(turn)) / 72, self.figure.dpi_scale_trans)
            t = self.owner().text(
                x,
                y,
                row,
                transform=transform + shift,
                fontsize=em,
                color=color or "none",
                fontweight="bold" if font in (2, 4) else "normal",
                fontstyle="italic" if font in (3, 4) else "normal",
                ha={0: "left", 0.5: "center", 1: "right"}[anchor],
                va="baseline",
                rotation=angle,
                rotation_mode="anchor",
                parse_math=bool(m.get("markup")),
            )
            if halo:
                t.set_path_effects([patheffects.withStroke(linewidth=2 * halo[1], foreground=halo[0])])
            self.add(m, t)

    def axis(self, m):
        """matplotlib's own axis, with the core's ticks and labels."""
        side = {1: "bottom", 2: "left", 3: "top", 4: "right"}[int(m["side"])]
        low = side in ("bottom", "top")
        axis = self.ax.xaxis if low else self.ax.yaxis
        at, labels = listed(m["at"]), each(m["labels"], len(listed(m["at"])))
        window = self.ax.get_xlim() if low else self.ax.get_ylim()
        axis.set_ticks(at, labels=labels)
        (self.ax.set_xlim if low else self.ax.set_ylim)(window)
        axis.set_ticks_position(side)
        em, lead = m["size"] * self.scale * self.fig["pointsize"], 1.2 * self.scale * self.fig["pointsize"]
        across = bool(m["perpendicular"])
        # Where the core has the baseline (figure_svg.c), and matplotlib, which
        # hangs a label from its top.
        bare = bool(m.get("bare"))
        tick = 0 if bare else 72 * m["tick"]
        gap = 72 * m["gap"] - tick
        pad = gap if across else gap + (0.8 if side in ("bottom", "right") else 0.2) * lead - (0.75 * em if side in ("bottom", "right") else 0)
        self.ax.tick_params(
            axis="x" if low else "y",
            length=tick,
            width=0.75,
            pad=pad,
            labelsize=em,
            color=m["line_color"],
            labelcolor=m["color"] or "none",
            labelrotation=90 if across == low else 0,
        )
        for label in axis.get_ticklabels():
            label.set_fontweight("bold" if m["font"] in (2, 4) else "normal")
            if not low and not across:
                label.set_va("center")
        axis.set_gid(m["role"])
        if not bare and len(at):
            from matplotlib.lines import Line2D

            ends = np.clip([at.min(), at.max()], *sorted(window))
            edge = [1, 1] if side in ("top", "right") else [0, 0]
            transform = self.ax.get_xaxis_transform() if low else self.ax.get_yaxis_transform()
            xy = (ends, edge) if low else (edge, ends)
            self.ax.add_artist(self.add(m, Line2D(*xy, transform=transform, color=m["line_color"], lw=0.75, solid_capstyle="round")))

    def frame(self, m):
        for side in self.ax.spines.values():
            side.set_visible(m["color"] is not None)
            side.set_color(m["color"] or "none")
            side.set_linewidth(0.75 * m["width"])
            side.set_gid(m["role"])
