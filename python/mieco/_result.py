# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""What a function returns."""

from __future__ import annotations

import os
from typing import TYPE_CHECKING, Any, Dict, Iterator, List, Mapping, Optional, Sequence, Union

import numpy as np

from ._node import Node, is_factor, is_frame, is_sparse, plain, sparse

if TYPE_CHECKING:
    import pandas as pd
    import scipy.sparse as sp

    from ._plot import Figure
    from ._types import Counts, Metadata, Tree

Path = Union[str, "os.PathLike[str]"]

# The attributes that Result has a property for.
OWN = {"names", "dim", "dimnames", "class", "levels", "row.names", "Labels", ".mieco"}


class Result:
    """The result of a mieco function: values, and what R's result has beside them.

    It can be used where NumPy takes an array, given to another function (whose
    result then continues its history), saved with :meth:`save` and read back
    with :func:`mieco.read_result`, in R and by the command line too.

    ``node`` is the whole of it (:class:`mieco.Node`), bit for bit; the
    properties are views of it. Two results are equal when their nodes are.

    >>> import mieco
    >>> study = mieco.example()
    >>> h = mieco.observed(study)
    >>> h
    <mieco.Result observed: Observed Features>
      36 double: P01d00, P01d07, P01d14, P02d00, P02d07, P02d14, ...
      [30. 30. 30. ... 28. 29. 27.]
      attrs: method
    >>> h.values[:3], h.names[:3]
    (array([30., 30., 30.]), ['P01d00', 'P01d07', 'P01d14'])
    >>> h.to_frame().head(2)
       sample  observed
    0  P01d00      30.0
    1  P01d07      30.0

    A test has several tables, its ``parts``, and its own values by name:

    >>> r = mieco.alpha_kruskal(h, "visit", study, pairwise=True)
    >>> r.parts
    ['tests', 'pairwise']
    >>> r.to_frame("pairwise").columns[:3].tolist()
    ['metric', 'group1', 'group2']
    >>> r["n"].values
    array([36], dtype=int32)
    >>> [step["fn"] for step in r.history]
    ['observed', 'alpha_kruskal']
    """

    __slots__ = ("node", "_fn", "_file", "_call", "_took")

    def __init__(self, node, fn=None, file=None, call=None, took=None):
        self.node = node
        self._fn = fn
        self._file = file  # The bytes of the result file that it is from,
        self._call = call  # and the record of the call in it.
        self._took = took  # The seconds that the call took which made it here.

    # ------------------------------------------------ values

    @property
    def values(self) -> Any:
        """The values, in the shape they have in R.

        An array for numbers and for true and false (a masked one when some of
        the integers or logicals are missing), a list of str or None for text
        and factors, a dict (or without names a list) for a list, a pandas
        DataFrame (without pandas a dict of columns) for a data frame, a SciPy
        csc array for a sparse table, and None for R's NULL. Distances are the lower triangle, column by column,
        which is SciPy's condensed form; see :meth:`to_square`.
        """
        if is_frame(self.node):
            try:
                return frame(self.node)
            except ImportError:
                pass
        if is_sparse(self.node):
            return sparse(self.node)
        return plain(self.node, scalars=False)

    def __array__(self, dtype=None, copy=None):
        if self.node.type not in ("logical", "integer", "double", "string"):
            if is_sparse(self.node):
                return self.values.toarray().astype(dtype or float)
            raise TypeError(f"a result that is a {self.node.type} is not an array: take what it holds, {self._parts()}.")
        out = np.asarray(self.values, object if self.node.type == "string" else None)
        if dtype is not None and out.dtype != dtype:
            return out.astype(dtype)
        return out.copy() if copy else out

    def __len__(self) -> int:
        return len(self.node)

    def __getitem__(self, key: Any) -> Any:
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

    def __iter__(self) -> Iterator[Any]:
        return (self[i] for i in range(len(self)))

    def __eq__(self, other):
        return self.node.identical(other.node) if isinstance(other, Result) else NotImplemented

    __hash__ = None  # type: ignore[assignment]

    def _parts(self):
        return ", ".join(repr(n) for n in self.node.names or []) or f"{len(self)} elements"

    # ------------------------------------------------ names

    @property
    def names(self) -> Optional[List[str]]:
        """The values' names (samples, for alpha diversity; parts, for a list), or None."""
        return self.node.names

    @property
    def dimnames(self) -> Optional[List[Optional[List[str]]]]:
        """The names of a matrix's rows and columns, each a list or None; or None."""
        if is_frame(self.node):
            rows = self.node.row_names
            return [rows if isinstance(rows, list) else None, self.node.names]
        if is_sparse(self.node):
            names = [None if d.type == "null" else list(d.values) for d in self.node.get("Dimnames").values]
            return names if any(names) else None
        return self.node.dimnames

    @property
    def labels(self) -> Optional[List[str]]:
        """The names of what the distances are between, or None."""
        return self.node.strings("Labels")

    @property
    def attrs(self) -> Dict[str, Any]:
        """R's other attributes, by name, as plain Python: ``method``, an ordination's ``eig``, ...."""
        return {name: plain(a) for name, a in self.node.attrs.items() if name not in OWN}

    @property
    def r_class(self) -> List[str]:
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
    def fn(self) -> Optional[str]:
        """The function that made it."""
        return self._info_text("fn") or self._fn or (self.call or {}).get("fn")

    @property
    def call(self) -> Optional[Dict[str, Any]]:
        """The record of the call, of a result from a file (``plans/cli.md``, "Call records"): a dict, or None."""
        import json

        return None if self._call is None else json.loads(self._call)

    @property
    def kind(self) -> List[str]:
        """What it is, most specific first: ``["alpha"]``, ``["permanova", "test"]``."""
        return self._info_list("kind")

    @property
    def title(self) -> Optional[str]:
        """What it is, in words."""
        return self._info_text("title")

    @property
    def plots(self) -> List[str]:
        """The plots that R's mieco draws of it, the default first."""
        return self._info_list("plots")

    @property
    def norm(self) -> List[str]:
        """The normalizations and transformations behind it, in order."""
        return self._info_list("norm")

    @property
    def history(self) -> List[Dict[str, Any]]:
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
        of the model's kind, which the section "Predictions" of its help in R has, and
        ``mieco.schema("predict")["kinds"]``:
        ``type``, ``margin`` and ``cpus``, ``n_axes``, ``prediction`` and ``vote``, or the new
        samples' ``data`` (or ``given``) for a fit with covariates, whose rows are matched to
        the samples of ``counts`` by name (by position when one of them has no names).
        """
        from ._call import run

        return run(".predict", {"object": self, "counts": counts, **args})

    # ------------------------------------------------ other forms

    def to_square(self) -> np.ndarray:
        """Distances as a square array, with 0 on its diagonal, in the order of ``labels``."""
        if "dist" not in self.r_class or self.node.type != "double":
            raise TypeError("to_square() is for distances (a result of class dist).")
        n = int(self.node.attrs["Size"].values[0])
        out = np.zeros((n, n))
        i, j = np.triu_indices(n, 1)  # the lower triangle's columns are the upper one's rows
        out[i, j] = out[j, i] = self.node.values
        return out

    @property
    def parts(self) -> List[str]:
        """The tables that :meth:`to_frame` gives of it, the default first; empty when it is one table."""
        from ._call import ask

        return list(ask(".result_parts", x=self.node).values)

    def _table(self, part):
        """One of its tables as a data frame's node, as ``as.data.frame(x, part = )`` gives it in R."""
        from ._call import ask

        if self.node.type == "null" or "phylo" in self.r_class:
            raise TypeError("this result has no table" + (": see to_newick()." if "phylo" in self.r_class else "."))
        return ask(".result_table", x=self.node, part=part)

    def to_frame(self, part: Optional[str] = None) -> pd.DataFrame:
        """The result, or one of its ``parts``, as a pandas DataFrame.

        It is the table that R's ``as.data.frame()`` gives and that the command line
        writes: a row per sample for alpha diversity and ordinations, a row per
        pair for distances, a row per feature or test for most others. A count
        table has its samples in the index.
        """
        node, kind = self.node, self.kind
        if node.type == "null" or "phylo" in self.r_class:
            self._table(part)  # says so
        import pandas as pd

        if part is None and not kind and is_frame(node):
            return frame(node)
        if part is None and self._is_table():
            rows, cols = self.dimnames or (None, None)
            if is_sparse(node):
                return pd.DataFrame.sparse.from_spmatrix(sparse(node), index=rows, columns=cols)  # type: ignore[attr-defined]
            return pd.DataFrame(plain(node), index=rows, columns=cols or [f"V{k + 1}" for k in range(node.dim[1])])
        return frame(self._table(part))

    def to_dict(self, part: Optional[str] = None) -> Dict[str, Any]:
        """The same table as a dict of columns, which needs no pandas: arrays of numbers, lists of text."""
        node = self._table(part)
        return dict(zip(node.names, (plain(v, scalars=False) for v in node.values)))

    def to_sparse(self) -> sp.csr_array:
        """A table of the input's kind, such as rarefied counts, as a SciPy csr array."""
        from scipy.sparse import csr_array

        if not self._is_table():
            raise TypeError("to_sparse() is for a table of samples by features.")
        return csr_array(self.values)

    def to_newick(self) -> str:
        """A tree as Newick text."""
        from ._call import ask

        if "phylo" not in self.r_class:
            raise TypeError("to_newick() is for a tree (a result of class phylo).")
        return ask(".write_tree", x=self.node).values[0].rstrip("\n")

    def _is_table(self):
        """Whether it is a matrix of the input's kind, or one that has no kind."""
        node, kind = self.node, self.kind
        if is_sparse(node):
            return True
        return node.type in ("logical", "integer", "double") and node.dim is not None and len(node.dim) == 2 and (not kind or "table" in kind or "batch" in kind)

    def save(self, path: Path, study: Optional[Dataset] = None) -> None:
        """Write it as a result file, a moxi file; gzipped when the name ends in ``.gz``.

        R's mieco and its command line read it, as they read their own, and any program that
        reads moxi files finds its matrices and tables in it, and what :func:`mieco.methods_text`
        says of it, with the references. ``study``: the
        :class:`mieco.Dataset` that it was made from, which then goes into the file. A result that
        was read from a file is written as it was there.

        Its history has a step for the function, which says when the file was written (``time``), how many
        seconds the call took (``duration``; not known of a result that wasn't made by a call here), and with what
        (``environment``: the system, the versions of mieco, its core, Python and NumPy, as JSON). So
        two files of one result have the same content but not the same bytes, unless the environment variable
        ``SOURCE_DATE_EPOCH`` is set: then the time is that, and there is no duration.
        """
        from ._dataset import save_result

        save_result(self, path, study)

    def plot(self, type: Optional[str] = None, *, width: float = 7, height: float = 7, **args: Any) -> Figure:
        """The plot of it, as R's ``plot_<type>()`` lays it out: a :class:`mieco.Figure`.

        ``type`` is one of ``plots``, by default the first, and ``args`` are
        that function's: ``ord.plot(groups="site", data=meta, ellipses="data")``. A
        notebook shows the figure; ``.save(path)`` writes it (SVG, PDF or PNG), and ``.draw()``
        gives it as a matplotlib figure. Colours are named as in CSS and matplotlib, whose "gray", "green", "maroon" and
        "purple" are not R's.
        """
        from ._plot import plot

        return plot(self, type, width, height, args)

    # ------------------------------------------------ printing

    def __repr__(self):
        node, info = self.node, []
        head = " ".join(x for x in ("mieco.Result", self.fn) if x) + (f": {self.title}" if self.title else "")
        if is_sparse(node):
            info.append(f"{' x '.join(str(k) for k in node.get('Dim').values)} sparse, {len(node.get('x'))} values")
        elif node.type == "list":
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
        step = (self.history or [{}])[-1]
        taken = step.get("keys")
        if taken:
            info.append("from the file's keys: " + ", ".join(f"{arg} = {step['args'][arg]!r} ({key})" for arg, key in taken.items()))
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

    ``keys`` says which columns of ``data`` hold whom each sample is of, when it was taken and
    in which batch it was processed, such as ``{"subject": "patient", "time": "day", "batch":
    "run"}``. A moxi file keeps them. Functions take the ``subjects``, ``states``, ``batch``, ... that
    they aren't given from there only when ``mieco.options.key_defaults`` is on
    (``help(mieco.options)``).

    ``samples`` and ``features`` name the rows and columns of a table that has no names
    of its own, as a SciPy sparse matrix:

    >>> import mieco
    >>> study = mieco.Dataset([[4, 0, 9], [0, 7, 1]], samples=["S1", "S2"], features=["A", "B", "C"], data={"site": ["gut", "skin"]})
    >>> study
    <mieco.Dataset: counts, 2 samples by 3 features
      samples: S1, S2
      features: A, B, C
      data: site>
    >>> study.to_frame()
        A  B  C
    S1  4  0  9
    S2  0  7  1
    >>> study.data["site"].tolist()
    ['gut', 'skin']
    >>> mieco.observed(study).values
    array([2., 2.])

    From an AnnData object: ``mieco.Dataset(a.X, data=a.obs, samples=a.obs_names, features=a.var_names)``.
    """

    __slots__ = ("node", "_parts")

    def __init__(
        self,
        counts: Optional[Counts] = None,
        data: Optional[Metadata] = None,
        taxonomy: Any = None,
        tree: Optional[Tree] = None,
        matrix: str = "counts",
        margin: int = 1,
        samples: Optional[Sequence[str]] = None,
        features: Optional[Sequence[str]] = None,
        keys: Optional[Mapping[str, str]] = None,
        _node: Any = None,
    ) -> None:
        from . import _dataset

        self.node = _node if _node is not None else _dataset.make(counts, data, taxonomy, tree, matrix, margin, samples, features, keys)
        self._parts = None

    def _part(self, name):
        if self._parts is None:
            from . import _dataset

            self._parts = _dataset.parts(self)
        return self._parts.get(name)

    @property
    def matrix(self) -> str:
        """The name of the matrix of counts."""
        return self._part("matrix").values[0]

    @property
    def samples(self) -> List[str]:
        """The names of the samples."""
        return list(self._part("samples").values)

    @property
    def features(self) -> List[str]:
        """The names of the features that have counts."""
        return list(self._part("features").values)

    @property
    def counts(self) -> Union[np.ndarray, sp.csr_array]:
        """The counts as an array, the samples in rows; of a dataset read with ``sparse=True``, a SciPy csr array."""
        node, turn = self._part("counts"), int(self._part("margin").values[0]) == 1
        if node.type == "list":
            return sparse(node).T if turn else sparse(node)
        values = plain(Node(node.type, node.values, {"dim": node.attrs["dim"]}), scalars=False)
        return values.T if turn else values

    def to_frame(self) -> pd.DataFrame:
        """The counts as a DataFrame, a row per sample."""
        import pandas as pd

        counts = self.counts
        make: Any = pd.DataFrame if isinstance(counts, np.ndarray) else pd.DataFrame.sparse.from_spmatrix  # type: ignore[attr-defined]
        return make(counts, index=self.samples, columns=self.features)

    @property
    def data(self) -> Optional[pd.DataFrame]:
        """The metadata of the samples: a DataFrame (without pandas a dict of columns), or None."""
        return self._view("data")

    @property
    def keys(self) -> Dict[str, str]:
        """The columns of ``data`` that hold the ``"subject"``, the ``"time"`` and the ``"batch"`` of each sample, as far as it says."""
        node = self._part("keys")
        return {} if node.type == "null" else dict(zip(node.names, node.values))

    @property
    def taxonomy(self) -> Optional[pd.DataFrame]:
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
    def tree(self) -> Optional[Result]:
        """The tree of the features, a :class:`mieco.Result`, or None."""
        node = self._part("tree")
        return None if node.type == "null" else Result(node)

    def _view(self, name):
        node = self._part(name)
        return None if node.type == "null" else Result(node).values

    def save(self, path: Path, format: Optional[str] = None, keys: Optional[Mapping[str, str]] = None) -> None:
        """Write it: ``format`` is ``"moxi"``, ``"json"`` (a BIOM table) or ``"table"`` (BIOM's text).

        By default the name says it: ``.biom`` and ``.json``, ``.tsv`` and ``.txt``, else a
        moxi file. Of a dataset that was read from a moxi file, all that the file has is written, with its
        hash in ``derived_from`` and a step in the history; attributes whose names begin with ``file_`` are
        the new file's own. A matrix that ``read_moxi(matrix=)`` named is the new file's default.
        ``keys``, as those of :class:`mieco.Dataset`, are written to a moxi file in place of its own.
        What a BIOM table has no place for is said (logger ``mieco``, at INFO).

        ``mieco convert`` writes the same content for the same study, in the same order, but not the same bytes: the
        step in the history says when it was made, how long it took and with what, as that of :meth:`Result.save`,
        and the arrays are compressed anew here, where ``mieco convert`` copies those of the file.
        """
        from . import _dataset

        if format is None:
            name = os.fsdecode(path)
            name = name[:-3] if name.endswith(".gz") else name
            format = "json" if name.endswith((".biom", ".json")) else "table" if name.endswith((".tsv", ".txt")) else "moxi"
        if format != "moxi" and format not in ("json", "table"):
            raise ValueError(f'`format` must be "moxi", "json" or "table", not {format!r}.')
        if keys and format != "moxi":
            raise ValueError("save(): `keys` are for a moxi file.")
        _dataset.save(self, path, format, keys)

    def __repr__(self):
        ranks = self._part("taxonomy").dimnames
        data = self._part("data").names
        lines = [f"<mieco.Dataset: {self.matrix}, {len(self.samples)} samples by {len(self.features)} features"]
        lines += [f"samples{preview(self.samples)}", f"features{preview(self.features)}"]
        lines += [f"data{preview(data)}"] if data else []
        lines += [f"taxonomy{preview(ranks[1])}"] if ranks else []
        lines += [f"keys: {', '.join(f'{k} = {v}' for k, v in self.keys.items())}"] if self.keys else []
        lines += ["tree"] if self._part("tree").type != "null" else []
        return "\n  ".join(lines) + ">"


def preview(names, n=6):
    if not names:
        return ""
    return ": " + ", ".join(str(v) for v in names[:n]) + (", ..." if len(names) > n else "")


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
