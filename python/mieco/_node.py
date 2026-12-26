# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Nodes: a value as R has it, a typed vector or a list with attributes.

What the core takes and gives (``src/core/mieco_api.h``) and what a result file
holds (``plans/cli.md``, "Nodes"). A node loses nothing: what it holds goes to
the core, to a file and back bit for bit.
"""

import struct

import numpy as np

# In the order of the core's MI_T_*.
TYPES = ("null", "logical", "integer", "double", "string", "list", "formula", "language", "dataset")
CODES = {name: code for code, name in enumerate(TYPES)}

#: The missing value of a logical or an integer: R's ``NA_integer_``.
NA_INT = -(2**31)

#: The missing value of a double, R's ``NA_real_``: the NaN whose low 32 bits
#: are 1954. Python sees a NaN; :func:`is_na` tells them apart.
NA_BITS = 0x7FF00000000007A2
NA = struct.unpack("<d", struct.pack("<Q", NA_BITS))[0]

NUMERIC = {"logical": np.dtype(np.int32), "integer": np.dtype(np.int32), "double": np.dtype(np.float64)}


def is_na(x):
    """Whether each value of ``x`` is R's NA: missing, and not a NaN that was computed.

    For an array of floats or a float; ``None`` and masked values are NA too.
    """
    if x is None:
        return True
    if isinstance(x, np.ma.MaskedArray):
        return np.ma.getmaskarray(x) | is_na(x.data)
    a = np.asarray(x)
    if a.dtype == object:
        out = np.frompyfunc(lambda v: v is None or (isinstance(v, float) and bool(is_na(v))), 1, 1)(a)
        return out.astype(bool) if a.ndim else bool(out)
    if a.dtype != np.float64:
        out = np.zeros(a.shape, bool)
    else:
        # By the low word alone, as R does: arithmetic sets a bit of the high one.
        low = np.ascontiguousarray(a).view(np.uint64).reshape(a.shape) & np.uint64(0xFFFFFFFF)
        out = np.isnan(a) & (low == 1954)
    return out if a.ndim else bool(out)


class Node:
    """A value as R has it.

    type
        One of "null", "logical", "integer", "double", "string", "list",
        "formula" and "language"; or "dataset", whose values are the core's
        handle of a :class:`mieco.Dataset`.
    values
        A vector: an int32 array for a logical (0, 1) or an integer, whose
        missing values are ``NA_INT``; a float64 array; a list of str, None for
        a missing one; a list of nodes; None for a null. A matrix is column by
        column.
    attrs
        R's attributes, nodes by name: ``names``, ``dim``, ``class``, ....
    """

    __slots__ = ("type", "values", "attrs")

    def __init__(self, type, values=None, attrs=None):
        self.type = type
        self.values = values
        self.attrs = {} if attrs is None else attrs

    def __len__(self):
        return 0 if self.values is None else 1 if self.type == "dataset" else len(self.values)

    def __repr__(self):
        attrs = f", attributes {', '.join(self.attrs)}" if self.attrs else ""
        return f"<mieco.Node {self.type}[{len(self)}]{attrs}>"

    def __eq__(self, other):
        return self.identical(other) if isinstance(other, Node) else NotImplemented

    __hash__ = None  # type: ignore[assignment]

    def identical(self, other):
        """The same type, values (bit for bit, so NA is not NaN) and attributes, in any order."""
        if self.type != other.type or len(self) != len(other) or self.attrs.keys() != other.attrs.keys():
            return False
        if self.type == "double":
            if not np.array_equal(self.values.view(np.int64), other.values.view(np.int64)):
                return False
        elif self.type in NUMERIC:
            if not np.array_equal(self.values, other.values):
                return False
        elif self.type == "dataset":
            if self.values is not other.values:
                return False
        elif self.values != other.values:
            return False
        return all(a.identical(other.attrs[name]) for name, a in self.attrs.items())

    # Pieces of a node, as plain Python.

    def strings(self, name):
        """The attribute ``name`` as a list of str, or None if there is none (or it isn't text)."""
        a = self.attrs.get(name)
        return list(a.values) if a is not None and a.type == "string" else None

    @property
    def names(self):
        return self.strings("names")

    @property
    def classes(self):
        return self.strings("class") or []

    @property
    def dim(self):
        a = self.attrs.get("dim")
        return None if a is None else tuple(int(k) for k in a.values)

    @property
    def dimnames(self):
        a = self.attrs.get("dimnames")
        return None if a is None else [None if d.type == "null" else list(d.values) for d in a.values]

    @property
    def row_names(self):
        """A data frame's: a list of str, or the number of its rows when they are only numbered."""
        a = self.attrs.get("row.names")
        if a is None:
            return None
        if a.type == "string":
            return list(a.values)
        if len(a) == 2 and a.type == "integer" and a.values[0] == NA_INT:  # R's short form
            return abs(int(a.values[1]))
        if a.type in ("integer", "double") and np.array_equal(a.values, np.arange(1, len(a) + 1)):
            return len(a)
        return None

    def get(self, name):
        """The element of a list called ``name``, or None."""
        names = self.names
        return self.values[names.index(name)] if self.type == "list" and names and name in names else None


def null():
    return Node("null")


def strings(values):
    return Node("string", list(values))


def integers(values):
    return Node("integer", np.asarray(values, np.int32))


def named_list(items):
    """A list node with names, from a dict of nodes."""
    return Node("list", list(items.values()), {"names": strings(items)})


# What _core.c takes and gives: tuples.


def pack(node):
    attrs = {name: pack(a) for name, a in node.attrs.items()} if node.attrs else None
    values = [pack(v) for v in node.values] if node.type == "list" else node.values
    return CODES[node.type], values, attrs


def unpack(x):
    code, values, attrs = x
    type = TYPES[code]
    if type in NUMERIC:
        # The array takes the bytearray over. (numpy.frombuffer() refuses an empty one.)
        values = np.frombuffer(values, NUMERIC[type]) if len(values) else np.empty(0, NUMERIC[type])
    elif type == "list":
        values = [unpack(v) for v in values]
    return Node(type, values, {name: unpack(a) for name, a in attrs.items()} if attrs else None)


# Plain Python.


def array(node):
    """A vector of numbers, or of true and false, as an array of its shape.

    Doubles are float64, NA among them as a NaN; integers are int32 and
    logicals bool, in a masked array when some are missing.
    """
    v = node.values
    if node.type != "double":
        missing = v == NA_INT
        if missing.any():
            v = np.ma.MaskedArray(np.where(missing, 0, v) if node.type == "logical" else v, missing)
        if node.type == "logical":
            v = v.astype(bool)
    return v if node.dim is None else v.reshape(node.dim, order="F")


def labels(node):
    """A factor's values as text."""
    levels = node.strings("levels")
    return [None if k == NA_INT else levels[k - 1] for k in node.values.tolist()]


def is_factor(node):
    return node.type == "integer" and "factor" in node.classes and node.strings("levels") is not None


def is_frame(node):
    return node.type == "list" and "data.frame" in node.classes


def is_sparse(node):
    """Whether it is the Matrix package's dgCMatrix, compressed columns."""
    return node.type == "list" and "dgCMatrix" in node.classes


def sparse(node):
    """The same as a SciPy csc array."""
    from scipy.sparse import csc_array

    shape = tuple(int(k) for k in node.get("Dim").values)
    return csc_array((node.get("x").values, node.get("i").values, node.get("p").values), shape=shape)


def plain(node, scalars=True):
    """A node as plain Python, whose attributes but names and dimensions are lost.

    With ``scalars``, one value without names is that value and not an array.
    """
    if node.type == "null":
        return None
    if node.type in ("formula", "language"):
        return node.values[0]
    if node.type == "list":
        frame = is_frame(node)  # whose columns stay columns, of one row too
        values = [plain(v, scalars=not frame) for v in node.values]
        names = node.names
        # (A name used twice, or an empty one, has no place in a dict.)
        return dict(zip(names, values)) if names is not None and all(names) and len(set(names)) == len(names) else values
    if node.type == "string":
        values = list(node.values)
        if node.dim is not None:
            out = np.empty(len(values), object)
            out[:] = values
            return out.reshape(node.dim, order="F")
    elif is_factor(node):
        values = labels(node)
    else:
        values = array(node)
    if scalars and len(node) == 1 and node.dim is None and node.names is None:
        v = values[0]
        return None if v is np.ma.masked else v.item() if isinstance(v, np.generic) else v
    return values
