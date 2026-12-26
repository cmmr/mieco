# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""What a function returns."""

import os

import numpy as np

from ._node import Node, is_factor, is_frame, labels, plain

# The attributes that Result has a property for.
OWN = {"names", "dim", "dimnames", "class", "levels", "row.names", "Labels", ".mieco"}


class Result:
    """The result of a mieco function: values, and what R's result has beside them.

    It can be used where NumPy takes an array, given to another function (whose
    result then continues its history), saved with :meth:`save` and read back
    with :func:`mieco.read_result`, in R and by the command line too.

    ``node`` is the whole of it (:class:`mieco.Node`), bit for bit; the
    properties are views of it. Two results are equal when their nodes are.
    """

    __slots__ = ("node", "_fn", "_file", "_call")

    def __init__(self, node, fn=None, file=None, call=None):
        self.node = node
        self._fn = fn
        self._file = file  # The bytes of the result file that it is from,
        self._call = call  # and the record of the call in it.

    # ------------------------------------------------ values

    @property
    def values(self):
        """The values, in the shape they have in R.

        An array for numbers and for true and false (a masked one when some of
        the integers or logicals are missing), a list of str or None for text
        and factors, a dict (or without names a list) for a list, a pandas
        DataFrame (without pandas a dict of columns) for a data frame, and
        None for R's NULL. Distances are the lower triangle, column by column,
        which is SciPy's condensed form; see :meth:`to_square`.
        """
        if is_frame(self.node):
            try:
                return frame(self.node)
            except ImportError:
                pass
        return plain(self.node, scalars=False)

    def __array__(self, dtype=None, copy=None):
        if self.node.type not in ("logical", "integer", "double", "string"):
            raise TypeError(f"a result that is a {self.node.type} is not an array: take what it holds, {self._parts()}.")
        out = np.asarray(self.values, object if self.node.type == "string" else None)
        if dtype is not None and out.dtype != dtype:
            return out.astype(dtype)
        return out.copy() if copy else out

    def __len__(self):
        return len(self.node)

    def __getitem__(self, key):
        """Of a list, or a data frame, its element by name or position; of an array, as NumPy has it."""
        node = self.node
        if node.type != "list":
            return self.values[key]
        if isinstance(key, str):
            found = node.get(key)
            if found is None:
                raise KeyError(f"{key!r}: the result has {self._parts()}")
            return Result(found)
        return Result(node.values[key])

    def __iter__(self):
        return (self[i] for i in range(len(self)))

    def __eq__(self, other):
        return self.node.identical(other.node) if isinstance(other, Result) else NotImplemented

    __hash__ = None

    def _parts(self):
        return ", ".join(repr(n) for n in self.node.names or []) or f"{len(self)} elements"

    # ------------------------------------------------ names

    @property
    def names(self):
        """The values' names (samples, for alpha diversity; parts, for a list), or None."""
        return self.node.names

    @property
    def dimnames(self):
        """The names of a matrix's rows and columns, each a list or None; or None."""
        if is_frame(self.node):
            rows = self.node.row_names
            return [rows if isinstance(rows, list) else None, self.node.names]
        return self.node.dimnames

    @property
    def labels(self):
        """The names of what the distances are between, or None."""
        return self.node.strings("Labels")

    @property
    def attrs(self):
        """R's other attributes, by name, as plain Python: ``method``, an ordination's ``eig``, ...."""
        return {name: plain(a) for name, a in self.node.attrs.items() if name not in OWN}

    @property
    def r_class(self):
        """The class of the result in R."""
        return self.node.classes

    # ------------------------------------------------ what made it

    def _info(self, name):
        info = self.node.attrs.get(".mieco")
        return None if info is None else info.get(name)

    def _info_list(self, name):
        x = self._info(name)
        return [] if x is None or x.type != "string" else list(x.values)

    def _info_text(self, name):
        x = self._info_list(name)
        return x[0] if x else None

    @property
    def fn(self):
        """The function that made it."""
        return self._info_text("fn") or self._fn or (self.call or {}).get("fn")

    @property
    def call(self):
        """The record of the call, of a result from a file (``plans/cli.md``, "Call records"): a dict, or None."""
        import json

        return None if self._call is None else json.loads(self._call)

    @property
    def kind(self):
        """What it is, most specific first: ``["alpha"]``, ``["permanova", "test"]``."""
        return self._info_list("kind")

    @property
    def title(self):
        return self._info_text("title")

    @property
    def plots(self):
        """The plots that R's mieco draws of it, the default first."""
        return self._info_list("plots")

    @property
    def norm(self):
        """The normalizations and transformations behind it, in order."""
        return self._info_list("norm")

    @property
    def history(self):
        """The functions that built it, in order, each a dict of ``fn``, ``args``, ``omitted``, ...."""
        x = self._info("history")
        return [] if x is None else plain(x)

    # ------------------------------------------------ new samples

    def predict(self, counts, **args):
        """What a fitted model says of new samples, as R's ``predict()`` does.

        For the results of ``random_forest()``, ``splsda()``, ``diablo()``,
        ``elastic_net()``, ``coda_lasso()`` and ``coda_lasso_pairwise()``. ``counts`` has
        the features that the model was fitted to, matched by name (a dict of tables, by
        block, for ``diablo()``), normalized as they were. The other arguments are those
        of the model's kind, which the section "Predictions" of its help in R has:
        ``type``, ``margin`` and ``cpus``, ``n_axes``, ``prediction`` and ``vote``, or the new
        samples' ``data`` (or ``given``) for a fit with covariates.
        """
        from ._call import run

        return run(".predict", {"object": self, "counts": counts, **args})

    # ------------------------------------------------ other forms

    def to_square(self):
        """Distances as a square array, with 0 on its diagonal, in the order of ``labels``."""
        if "dist" not in self.r_class or self.node.type != "double":
            raise TypeError("to_square() is for distances (a result of class dist).")
        n = int(self.node.attrs["Size"].values[0])
        out = np.zeros((n, n))
        i, j = np.triu_indices(n, 1)  # the lower triangle's columns are the upper one's rows
        out[i, j] = out[j, i] = self.node.values
        return out

    def to_frame(self):
        """The result as a pandas DataFrame, as R's ``as.data.frame()`` gives it.

        Alpha diversity has a row per sample, distances have a row per pair, a
        count table has its samples in the index, and a result that is a data
        frame is that one. Other results are not tabled in Python yet: take a
        part of one (``result["table"].to_frame()``), or write the table with
        the command line's ``--out``.
        """
        import pandas as pd

        node, kind = self.node, self.kind
        if is_frame(node):
            return tidy(node) if kind else frame(node)
        if node.type == "double" and node.dim is None and "alpha" in kind:
            return pd.DataFrame({"sample": node.names or numbered(len(node)), self._value_name("value"): node.values})
        if node.type == "double" and "dist" in self.r_class:
            n = int(node.attrs["Size"].values[0])
            names = np.array(self.labels or numbered(n), object)
            i, j = np.triu_indices(n, 1)
            name = self._value_name("distance")
            name = "distance" if name in ("item1", "item2") else name
            out = {"item1": names[i], "item2": names[j], name: node.values}
            for key, a in node.attrs.items():  # other values per pair, such as p_value
                if key not in OWN | {"Size", "Diag", "Upper", "method", "call", name}:
                    if a.type in ("integer", "double") and a.dim is None and len(a) == len(node) and not is_factor(a):
                        out[key] = series(a)
            return pd.DataFrame(out)
        if node.type in ("logical", "integer", "double") and node.dim is not None and len(node.dim) == 2 and (not kind or "table" in kind):
            rows, cols = node.dimnames or (None, None)
            return pd.DataFrame(plain(node), index=rows, columns=cols or [f"V{k + 1}" for k in range(node.dim[1])])
        raise NotImplementedError(
            f"{self.fn or 'this result'}: to_frame() has no table for this kind of result ({', '.join(kind) or node.type}) yet. "
            "Take a part of it, or write the table with the command line's --out."
        )

    def _value_name(self, default):
        """The column of the values: the metric's id."""
        method = self.node.strings("method")
        return method[0] if method and len(method) == 1 and method[0] is not None else default

    def save(self, path, study=None):
        """Write it as a result file, a moxi file; gzipped when the name ends in ``.gz``.

        R's mieco and its command line read it, as they read their own, and any program that
        reads moxi files finds its matrices and tables in it. ``study``: the
        :class:`mieco.Dataset` that it was made from, which then goes into the file. A result that
        was read from a file is written as it was there.
        """
        from ._dataset import save_result

        save_result(self, path, study)

    def plot(self, type=None, *, width=7, height=7, **args):
        """The plot of it, as R's ``plot_<type>()`` draws it: a :class:`mieco.Figure`.

        ``type`` is one of ``plots``, by default the first, and ``args`` are
        that function's: ``ord.plot(groups="site", data=meta, ellipses="data")``. A
        notebook shows the figure; ``.save(path)`` writes it, and ``.draw()``
        gives it as a matplotlib figure. The core draws the scatter of an
        ordination so far (:class:`mieco.NotNativeError` for the others).
        """
        from ._plot import plot

        return plot(self, type, width, height, args)

    # ------------------------------------------------ printing

    def __repr__(self):
        node, info = self.node, []
        head = " ".join(x for x in ("mieco.Result", self.fn) if x) + (f": {self.title}" if self.title else "")
        if node.type == "list":
            n = len(node)
            info.append(
                f"{len(node.values[0]) if n else node.row_names or 0} rows: {self._parts()}"
                if is_frame(node)
                else f"a list: {self._parts()}"
            )
        elif "dist" in self.r_class:
            info.append(f"distances between {int(node.attrs['Size'].values[0])} items{preview(self.labels)}")
        elif node.dim is not None:
            info.append(f"{' x '.join(map(str, node.dim))} {node.type}")
            for what, names in zip(("rows", "columns"), node.dimnames or []):
                if names:
                    info.append(f"{what}{preview(names)}")
        else:
            info.append(f"{len(node)} {node.type}{preview(node.names)}")
        if node.type != "list":
            info += np.array2string(np.asarray(self.values), threshold=20, edgeitems=3).split("\n") if len(node) else []
        others = [name for name in node.attrs if name not in OWN]
        if others:
            info.append("attrs: " + ", ".join(others))
        return "\n  ".join([f"<{head}>", *info])


class Dataset:
    """A study: a count table, with what is known of its samples and features.

    From :func:`mieco.read_moxi` or :func:`mieco.read_biom`, or made of objects:
    ``counts``, any table that mieco's functions take, with its samples in rows
    (``margin=2``: in columns); ``data``, a DataFrame (or a dict of columns) with a row per
    sample; ``taxonomy``, a DataFrame with a row per feature and a column per rank;
    and ``tree``, Newick text, the path of such a file, or a result that is a tree.

    It is given to mieco's functions as ``counts``, as ``data`` and as ``tree``, and is
    then read where it lies: nothing is converted from call to call. With a dataset as
    ``counts``, its metadata need not be given when another argument names a column of it:
    ``mieco.da_wilcoxon(study, groups="site")``. It never changes.
    """

    __slots__ = ("node", "_parts")

    def __init__(self, counts=None, data=None, taxonomy=None, tree=None, matrix="counts", margin=1, _node=None):
        from . import _dataset

        self.node = _node if _node is not None else _dataset.make(counts, data, taxonomy, tree, matrix, margin)
        self._parts = None

    def _part(self, name):
        if self._parts is None:
            from . import _dataset

            self._parts = _dataset.parts(self)
        return self._parts.get(name)

    @property
    def matrix(self):
        """The name of the matrix of counts."""
        return self._part("matrix").values[0]

    @property
    def samples(self):
        """The names of the samples."""
        return list(self._part("samples").values)

    @property
    def features(self):
        """The names of the features that have counts."""
        return list(self._part("features").values)

    @property
    def counts(self):
        """The counts as an array, the samples in rows; of a dataset read with ``sparse=True``, a SciPy csr array."""
        node, turn = self._part("counts"), int(self._part("margin").values[0]) == 1
        if node.type == "list":
            from scipy.sparse import csc_array, csr_array

            arrays = (node.get("x").values, node.get("i").values, node.get("p").values)
            rows, cols = (int(k) for k in node.get("Dim").values)
            return csr_array(arrays, shape=(cols, rows)) if turn else csc_array(arrays, shape=(rows, cols))
        values = plain(Node(node.type, node.values, {"dim": node.attrs["dim"]}), scalars=False)
        return values.T if turn else values

    @property
    def data(self):
        """The metadata of the samples: a DataFrame (without pandas a dict of columns), or None."""
        return self._view("data")

    @property
    def taxonomy(self):
        """The taxonomy of the features, a DataFrame with a column per rank (without pandas an array), or None."""
        node = self._part("taxonomy")
        if node.type == "null":
            return None
        values, (rows, cols) = plain(node, scalars=False), node.dimnames
        try:
            import pandas as pd
        except ImportError:
            return values
        return pd.DataFrame(values, index=rows, columns=cols)

    @property
    def tree(self):
        """The tree of the features, a :class:`mieco.Result`, or None."""
        node = self._part("tree")
        return None if node.type == "null" else Result(node)

    def _view(self, name):
        node = self._part(name)
        return None if node.type == "null" else Result(node).values

    def save(self, path, format=None):
        """Write it: ``format`` is ``"moxi"``, ``"json"`` (a BIOM table) or ``"table"`` (BIOM's text).

        By default the name says it: ``.biom`` and ``.json``, ``.tsv`` and ``.txt``, else a
        moxi file. Of a dataset that was read from a moxi file, all that the file has is written.
        """
        from . import _dataset

        if format is None:
            name = os.fsdecode(path)
            name = name[:-3] if name.endswith(".gz") else name
            format = "json" if name.endswith((".biom", ".json")) else "table" if name.endswith((".tsv", ".txt")) else "moxi"
        if format != "moxi" and format not in ("json", "table"):
            raise ValueError(f'`format` must be "moxi", "json" or "table", not {format!r}.')
        _dataset.save(self, path, format)

    def __repr__(self):
        ranks = self._part("taxonomy").dimnames
        data = self._part("data").names
        lines = [f"<mieco.Dataset: {self.matrix}, {len(self.samples)} samples by {len(self.features)} features"]
        lines += [f"samples{preview(self.samples)}", f"features{preview(self.features)}"]
        lines += [f"data{preview(data)}"] if data else []
        lines += [f"taxonomy{preview(ranks[1])}"] if ranks else []
        lines += ["tree"] if self._part("tree").type != "null" else []
        return "\n  ".join(lines) + ">"


def preview(names, n=6):
    if not names:
        return ""
    return ": " + ", ".join(str(v) for v in names[:n]) + (", ..." if len(names) > n else "")


def numbered(n):
    return [str(k + 1) for k in range(n)]


def series(node):
    """A column. Text, and integers and logicals of which some are missing, are of pandas' types with an NA."""
    import pandas as pd

    if is_factor(node):
        codes = np.where(node.values > 0, node.values - 1, -1)
        return pd.Categorical.from_codes(codes, node.strings("levels"), ordered="ordered" in node.classes)
    x = plain(Node(node.type, node.values), scalars=False)
    if isinstance(x, np.ma.MaskedArray):
        x = pd.array(x.tolist(), dtype="boolean" if node.type == "logical" else "Int32")
    if node.type == "list":
        col = np.empty(len(x), object)
        col[:] = x if isinstance(x, list) else list(x.values())
        return col
    return pd.array(x, dtype="string") if node.type == "string" else x


def frame(node):
    """R's data frame as pandas', its row names as the index."""
    import pandas as pd

    rows = node.row_names
    index = (
        pd.Index(rows, dtype=object)
        if isinstance(rows, list)
        else pd.RangeIndex(rows if rows is not None else len(node.values[0]) if len(node) else 0)
    )
    cols = []
    for v in node.values:
        s = pd.Series(series(v))
        s.index = index
        cols.append(s)
    if not cols:
        return pd.DataFrame(index=index)
    out = pd.concat(cols, axis=1)
    out.columns = node.names
    return out


def tidy(node):
    """The same with its row names, when no column has them, as a first column ``name``, as as.data.frame() gives a result."""
    out, rows = frame(node), node.row_names
    if isinstance(rows, list):
        if "name" not in out.columns and not any(list(as_text(v)) == rows for v in node.values):
            out.insert(0, "name", rows)
        out = out.reset_index(drop=True)
    return out


def as_text(node):
    from ._numbers import number

    if is_factor(node):
        return labels(node)
    if node.type in ("integer", "double"):
        return [number(v) if v == v else None for v in node.values.tolist()]
    return node.values
