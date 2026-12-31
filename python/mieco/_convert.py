# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Python's objects as nodes. README.md, "Types", has the rules for users."""

import numbers
import os
import sys

import numpy as np

from ._errors import InputError
from ._node import NA, NA_INT, Node, integers, named_list, null, strings
from ._numbers import number, number_text
from ._result import Dataset, Result

INT_MAX = 2**31 - 1


class Refused(ValueError):
    """A value that no node can hold; argument() adds the argument's name."""


def argument(name, value, convert=None):
    """The node of the argument ``name``: ``convert(value)``, by default node(value)."""
    try:
        return (convert or node)(value)
    except Refused as e:
        raise InputError(f"`{name}`: {e}", arg=name) from None


def loaded(module):
    """A module that the user's objects are of only if it has been imported."""
    return sys.modules.get(module)


def is_frame(x):
    pd = loaded("pandas")
    return pd is not None and isinstance(x, pd.DataFrame)


def is_sparse(x):
    sp = loaded("scipy.sparse")
    return sp is not None and sp.issparse(x)


def node(x):
    """The node of any object that has one."""
    if x is None:
        return null()
    if isinstance(x, Result):
        return x.node
    if isinstance(x, Node):
        return x
    if isinstance(x, Dataset):
        return x.node
    if isinstance(x, (np.ndarray, np.generic)):
        return array_node(x)
    if isinstance(x, (str, numbers.Real)):  # (bool and int are Real)
        return vector([x])
    if isinstance(x, (list, tuple)):
        return list_node(x)
    if isinstance(x, dict):
        for k in x:
            if not isinstance(k, str):
                raise Refused(f"the keys of a dict become names, so they must be text, not {k!r}.")
        return named_list({k: node(v) for k, v in x.items()})
    if is_sparse(x):
        return sparse_node(x)
    if is_frame(x):
        return frame_node(x)
    pd = loaded("pandas")
    if pd is not None:
        if isinstance(x, pd.Series):
            out = column(x)
            names = index_names(x.index)
            if names is not None:
                out.attrs["names"] = strings(names)
            return out
        if isinstance(x, (pd.Index, pd.api.extensions.ExtensionArray)):
            return column(pd.Series(x))
        if x is pd.NA:
            return Node("logical", np.array([NA_INT], np.int32))
    if hasattr(x, "__array__"):
        return array_node(np.asarray(x))
    raise Refused(f"a {type(x).__module__}.{type(x).__qualname__} can't be given to mieco.")


def typed(x, type, words=False):
    """The node of an argument of the schema's ``type``.

    R writes 2 for a double and 2L for an integer, and Python 2 for both, so
    numbers take the type that the argument has, as on the command line.
    ``words``: it takes numbers and words, and so a list of both.
    """
    if words and both(x):
        return strings(v if isinstance(v, str) else number(v) for v in x)
    out = node(x)
    if type in ("number", "list") and out.type == "integer" and not out.attrs:
        return vector_node(np.ma.MaskedArray(out.values, out.values == NA_INT).astype(np.float64))
    if type == "integer" and out.type == "double" and not out.attrs:
        v = out.values
        if len(v) and np.isfinite(v).all() and (v == np.floor(v)).all() and np.abs(v).max() <= INT_MAX:
            return integers(v)
    return out


def both(x):
    """Whether it is a list of numbers and text, such as ``[0.3, "sqrt"]``: text to R, ``c(0.3, "sqrt")``, and to the core."""
    return (
        isinstance(x, (list, tuple))
        and all(isinstance(v, (str, numbers.Real)) and not isinstance(v, (bool, np.bool_)) for v in x)
        and len({isinstance(v, str) for v in x}) == 2
    )


def newick(x):
    """The text of a tree or, for a path, that of the file, which the core doesn't read."""
    if isinstance(x, os.PathLike) or (isinstance(x, str) and x.strip() and x.strip()[0] not in "(["):
        with open(x if isinstance(x, os.PathLike) else x.strip(), encoding="utf-8-sig") as file:
            return Node("string", ["\n".join(file.read().splitlines())], {".file": Node("logical", np.array([1], np.int32))})
    return node(x)


# ---------------------------------------------------------------- vectors


def list_node(x):
    """A list of values of one kind as a vector, any other as a list."""
    if len(x) and all(v is None or isinstance(v, (str, numbers.Real, np.bool_)) for v in x):
        out = vector(x, mixed=False)
        if out is not None:
            return out
    return Node("list", [node(v) for v in x])


def vector(x, mixed=True):
    """A vector of plain values, None for a missing one. Of several kinds: refused, or (not ``mixed``) None."""
    has = [v for v in x if v is not None]
    if all(isinstance(v, (bool, np.bool_)) for v in has):
        return Node("logical", np.array([NA_INT if v is None else int(v) for v in x], np.int32))
    if all(isinstance(v, str) for v in has):
        return strings(None if v is None else str(v) for v in x)
    if not any(isinstance(v, (bool, np.bool_, str)) for v in has):
        if all(isinstance(v, numbers.Integral) for v in has):
            for v in has:
                if not -INT_MAX <= v <= INT_MAX:
                    raise Refused(too_large(v))
            return Node("integer", np.array([NA_INT if v is None else int(v) for v in x], np.int32))
        out = np.empty(len(x), np.float64)
        for i, v in enumerate(x):
            out[i] = NA if v is None else v
        return Node("double", out)
    if mixed:
        raise Refused("text, numbers and true or false can't be mixed.")
    return None


def too_large(v):
    return f"the integer {v} is beyond the 32 bits that mieco's integers have. Give it as a float."


# ---------------------------------------------------------------- arrays


def plain_array(x):
    """An array of numbers as (type, array), int32 or float64; the array itself when it is one.

    bool is a logical, any integer an integer and any float a double. The
    values of a masked array that are masked are NA.
    """
    mask = None
    if isinstance(x, np.ma.MaskedArray):
        mask = np.ma.getmaskarray(x)
        x = x.data
    x = np.asarray(x)
    kind, size = x.dtype.kind, x.dtype.itemsize
    if kind == "b":
        type, dtype, missing = "logical", np.int32, NA_INT
    elif kind in "iu":
        type, dtype, missing = "integer", np.int32, NA_INT
        if size > 4 or (kind == "u" and size == 4):
            v = x if mask is None else x[~mask]
            if v.size and (v.max() > INT_MAX or v.min() < -INT_MAX):
                raise Refused(too_large(v.max() if v.max() > INT_MAX else v.min()))
    elif kind == "f" and size <= 8:
        type, dtype, missing = "double", np.float64, NA
    else:
        raise Refused(f"an array of {x.dtype} can't be given to mieco: only of bool, integers, floats up to 64 bits, or text.")
    if x.dtype != dtype or not x.dtype.isnative or not x.flags.aligned:
        x = x.astype(np.dtype(dtype), order="K")
    if mask is not None and mask.any():
        x = np.array(x, order="K")
        x[mask] = missing
    return type, x


def vector_node(x):
    type, values = plain_array(x)
    return Node(type, by_columns(values))


def by_columns(x):
    """An array as a vector, column by column: its own memory when that is its order."""
    return x.ravel(order="F") if x.flags.f_contiguous else np.asfortranarray(x).ravel(order="F")


def array_node(x):
    if not isinstance(x, np.ma.MaskedArray):
        x = np.asarray(x)
    if x.dtype.kind in "OUT":
        out = object_vector(x.ravel(order="F").tolist())
    else:
        out = vector_node(x)
    if x.ndim > 1:
        out.attrs["dim"] = integers(x.shape)
    return out


def object_vector(x):
    """The values of an array of objects as a vector: None and pandas' NA are missing, and NaN among text."""
    pd = loaded("pandas")
    values = []
    for v in x:
        if v is None or (pd is not None and v is pd.NA):
            v = None
        elif not isinstance(v, (str, numbers.Real, np.bool_)):
            raise Refused(f"a value of the type {type(v).__name__} can't be given to mieco: {str(v)[:40]!r}.")
        values.append(v)
    # NaN stands for a missing value beside text, and among true and false.
    has = [v for v in values if not (v is None or (isinstance(v, float) and v != v))]
    if has and all(isinstance(v, (str, bool, np.bool_)) for v in has):
        values = [None if isinstance(v, float) else v for v in values]
    return vector(values)


# ---------------------------------------------------------------- tables


def matrix(x, transpose=False):
    """A table of counts (or another matrix) as (node, transposed).

    With ``transpose``, an array that lies row by row in memory, and SciPy's
    csr, are given as they lie: as the transposed matrix, not copied.
    """
    if isinstance(x, (Result, Node, Dataset)):
        return node(x), False
    pd = loaded("pandas")
    if pd is not None and isinstance(x, pd.Series):
        return node(x), False
    if is_sparse(x):
        if transpose and x.format == "csr":
            return csc_node(x, x.shape[::-1]), True
        return sparse_node(x), False

    names = None
    if is_frame(x):
        names = [index_names(x.index), index_names(x.columns)]
        bad = [c for c, t in x.dtypes.items() if t.kind not in "biuf"]
        if bad:
            raise Refused(f"the column {str(bad[0])!r} of the table does not hold numbers.")
        # (Columns that can be missing, pandas' Int64 and Float64, become floats.)
        ext = [t for t in x.dtypes if not isinstance(t, np.dtype)]
        x = x.to_numpy(np.float64, na_value=NA) if ext else x.to_numpy()
        if x.dtype.kind == "O":  # numbers beside true and false
            x = x.astype(np.float64)
    elif not isinstance(x, np.ndarray):
        if not hasattr(x, "__array__"):
            x = nested(x)
            if not isinstance(x, np.ndarray):
                return node(x), False
        x = np.asarray(x)

    if x.ndim != 2 or x.dtype.kind in "OUT":
        return node(x), False
    type, values = plain_array(x)
    if type == "logical":
        type = "integer"  # presence and absence, as counts
    flip = transpose and values.flags.c_contiguous and not values.flags.f_contiguous
    if flip:
        values = values.T
    out = Node(type, by_columns(values), {"dim": integers(values.shape)})
    if names is not None and any(n is not None for n in names):
        out.attrs["dimnames"] = Node("list", [null() if n is None else strings(n) for n in (names[::-1] if flip else names)])
    return out, flip


def nested(x):
    """Rows as lists, as an array; anything else as it is."""
    if isinstance(x, (list, tuple)) and x and all(isinstance(r, (list, tuple, np.ndarray)) for r in x) and len({len(r) for r in x}) == 1:
        a = np.array(x)
        if a.ndim == 2 and a.dtype.kind in "biuf":
            return a
    return x


def sparse_node(x):
    if len(x.shape) != 2:
        raise Refused("a sparse array must have two dimensions.")
    return csc_node(x.tocsc(), x.shape)


def csc_node(x, shape):
    """Compressed columns, or the compressed rows of the transposed matrix, as the Matrix package's dgCMatrix.

    float64 values are not copied, nor are 32-bit indices.
    """
    if not x.has_canonical_format:  # sorted, each cell once
        x = x.copy()
        x.sum_duplicates()
    if x.dtype.kind not in "biuf" or x.dtype.itemsize > 8:
        raise Refused(f"a sparse array of {x.dtype} can't be given to mieco.")
    n = int(x.indptr[-1])  # (its arrays may be longer)
    parts = {
        "i": vector_node(x.indices[:n]),
        "p": vector_node(x.indptr),
        "Dim": integers(shape),
        "Dimnames": Node("list", [null(), null()]),
        "x": vector_node(x.data[:n].astype(np.float64, copy=False)),
    }
    out = named_list(parts)
    out.attrs["class"] = strings(["dgCMatrix"])
    return out


def index_names(index):
    """The labels of a pandas index as text; None for pandas' own numbering."""
    pd = loaded("pandas")
    if isinstance(index, pd.RangeIndex) and index.start == 0 and index.step == 1:
        return None
    if isinstance(index, pd.MultiIndex):
        raise Refused("a table with several levels of names (a pandas MultiIndex) can't be given to mieco.")
    if index.hasnans:
        raise Refused("the names of the table's rows and columns must not be missing.")
    return [str(v) for v in index]


def frame_node(x):
    """A pandas DataFrame as R's data frame."""
    columns = [str(c) for c in x.columns]
    if len(set(columns)) < len(columns):
        raise Refused("two columns of the table have the same name.")
    values = []
    for j, name in enumerate(columns):
        try:
            values.append(column(x.iloc[:, j]))
        except Refused as e:
            raise Refused(f"the column {name!r}: {e}") from None
    rows = index_names(x.index)
    if rows is not None and len(set(rows)) < len(rows):
        raise Refused("two rows of the table have the same name.")
    return Node(
        "list",
        values,
        {
            "names": strings(columns),
            "class": strings(["data.frame"]),
            "row.names": integers(np.arange(1, len(x) + 1)) if rows is None else strings(rows),
        },
    )


def metadata(x):
    """Sample metadata as R's data frame: a DataFrame, or a dict of columns, each one value per sample.

    The samples' names are the DataFrame's index, or the column ``.sample``.
    Anything else is given as it is.
    """
    if not isinstance(x, dict):
        return node(x)
    names, values = [], []
    for name, v in x.items():
        if not isinstance(name, str):
            raise Refused(f"the keys of a dict of columns are their names, so they must be text, not {name!r}.")
        try:
            col = node(np.asarray(v, object) if isinstance(v, tuple) else v)
            if col.type not in ("logical", "integer", "double", "string") or col.dim is not None:
                raise Refused("it must hold one number, text or true or false per sample.")
        except Refused as e:
            raise Refused(f"the column {name!r}: {e}") from None
        col.attrs.pop("names", None)
        names.append(name)
        values.append(col)
    sizes = {len(v) for v in values}
    if len(sizes) > 1:
        raise Refused("the columns must have as many values as each other: " + ", ".join(f"{n!r} has {len(v)}" for n, v in zip(names, values)) + ".")
    n = sizes.pop() if sizes else 0
    return Node(
        "list", values, {"names": strings(names), "class": strings(["data.frame"]), "row.names": integers(np.arange(1, n + 1))}
    )


def dates(s):
    """A Series of dates as R's: days since 1970."""
    pd = loaded("pandas")
    missing = s.isna().to_numpy(bool)
    if getattr(s.dt, "tz", None) is not None or (s[~missing].dt.normalize() != s[~missing]).any():
        raise Refused("times of day can't be given to mieco: turn them into dates (.dt.normalize()), numbers or text.")
    days = np.full(len(s), NA)
    days[~missing] = (s[~missing] - pd.Timestamp(0)).dt.days.to_numpy(np.float64)
    return Node("double", days, {"class": strings(["Date"])})


def column(s):
    """A pandas Series as a vector. What pandas calls missing, NaN too, is NA."""
    pd = loaded("pandas")
    types = pd.api.types
    dtype, missing = s.dtype, s.isna().to_numpy(bool)
    if isinstance(dtype, pd.CategoricalDtype):
        levels = dtype.categories
        if types.is_float_dtype(levels) or types.is_integer_dtype(levels):
            levels = number_text(levels.to_numpy())
        codes = s.cat.codes.to_numpy().astype(np.int32) + np.int32(1)
        codes[missing] = NA_INT
        cls = ["ordered", "factor"] if dtype.ordered else ["factor"]
        return Node("integer", codes, {"levels": strings(str(v) for v in levels), "class": strings(cls)})
    if types.is_bool_dtype(dtype) or types.is_integer_dtype(dtype) or types.is_float_dtype(dtype):
        if isinstance(dtype, np.dtype):
            x = s.to_numpy()
        else:  # pandas' own types, which have a missing value of theirs
            kind = bool if types.is_bool_dtype(dtype) else np.float64 if types.is_float_dtype(dtype) else np.int64
            x = np.zeros(len(s), kind)
            x[~missing] = s[~missing].to_numpy(kind)
        return vector_node(np.ma.MaskedArray(x, missing) if missing.any() else x)
    if types.is_datetime64_any_dtype(dtype):
        return dates(s)
    if dtype == object or types.is_string_dtype(dtype):
        values = [None if na else v for v, na in zip(s.tolist(), missing.tolist())]
        return object_vector(values) if dtype == object else strings(values)
    raise Refused(f"values of the type {dtype} can't be given to mieco: turn them into numbers, text or categories.")
