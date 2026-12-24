# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Result files, to the byte as R writes them: plans/cli.md, "Result files"
(R's own: node_write() and node_read() in R/cli_json.r, cli_result_write() in
R/cli_files.r)."""

import base64
import gzip
import json
import os
import uuid

import numpy as np

from . import _core
from ._errors import InputError
from ._node import CODES, NA, NA_INT, NUMERIC, Node, integers, is_na, strings
from ._numbers import number
from ._result import Result

VERSION = 1

# More doubles than this are written as base64, unless all are whole numbers.
MAX_DECIMAL = 1000


# ---------------------------------------------------------------- writing


def text(s):
    """A JSON string; None is null. (json's escapes are the ones that R writes.)"""
    return json.dumps(s, ensure_ascii=False)


def texts(values):
    return "[" + ",".join(map(text, values)) + "]"


def value(v):
    """Plain Python (what a file's other members were read as) as JSON."""
    if isinstance(v, dict):
        return "{" + ",".join(f"{text(k)}:{value(x)}" for k, x in v.items()) + "}"
    if isinstance(v, list):
        return "[" + ",".join(map(value, v)) + "]"
    if v is None or isinstance(v, (str, bool)):
        return text(v)
    return number(v)


def scalars(node):
    v = node.values
    if node.type == "string":
        return texts(v)
    if node.type == "logical":
        out = ["null" if k == NA_INT else "true" if k else "false" for k in v.tolist()]
    elif node.type == "integer":
        out = ["null" if k == NA_INT else str(k) for k in v.tolist()]
    elif np.isfinite(v).all():
        out = map(number, v.tolist())
    else:
        odd = {float("inf"): '"Inf"', float("-inf"): '"-Inf"'}
        out = [
            "null" if na else '"NaN"' if x != x else odd.get(x) or number(x)
            for x, na in zip(v.tolist(), is_na(v).tolist())
        ]
    return "[" + ",".join(out) + "]"


def encode(v):
    na = is_na(v)
    if na.any():  # with R's own bits
        v = v.copy()
        v[na] = NA
    return base64.b64encode(v.astype("<f8", copy=False).tobytes()).decode("ascii")


def write_node(node, add):
    """Pass the text of a node to add(), piece by piece."""
    if node.type == "null":
        return add('{"type":"null"}')
    attrs = dict(node.attrs)
    add(f'{{"type":"{node.type}"')

    def own(name, member):
        a = attrs.get(name)
        if a is not None and a.type == "string":
            add(f',"{member}":{texts(a.values)}')
            del attrs[name]

    own("class", "class")
    if node.type in ("formula", "language"):
        add(f',"text":{text(node.values[0])}')
    else:
        own("names", "names")
        rows = node.row_names
        if rows is not None:
            add(f',"row_names":{texts(rows) if isinstance(rows, list) else rows}')
            del attrs["row.names"]
        own("levels", "levels")
        if "dim" in attrs:
            add(f',"dim":[{",".join(map(str, node.dim))}]')
            del attrs["dim"]
        if "dimnames" in attrs:
            add(f',"dimnames":[{",".join("null" if d is None else texts(d) for d in node.dimnames)}]')
            axes = attrs.pop("dimnames").names
            if axes is not None:
                add(f',"axes":{texts(axes)}')
        if node.type == "list":
            add(',"values":[')
            for k, v in enumerate(node.values):
                if k:
                    add(",")
                write_node(v, add)
            add("]")
        elif node.type == "double" and len(node) > MAX_DECIMAL and not whole(node.values):
            add(f',"base64":"{encode(node.values)}"')
        else:
            add(f',"values":{scalars(node)}')
    if attrs:
        add(',"attributes":{')
        for k, (name, a) in enumerate(attrs.items()):
            add(f'{"," if k else ""}{text(name)}:')
            write_node(a, add)
        add("}")
    add("}")


def whole(v):
    return bool(np.isfinite(v).all() and (v == np.floor(v)).all())


def head(result):
    """The members before ``value``. What a result hasn't is left out.

    A result read from a file keeps the file's. One made here has no
    ``methods`` (R writes that text) and no ``call`` (a record of files).
    """
    if result._head.get("mieco_result"):
        return result._head
    out = {
        "mieco_result": VERSION,
        "mieco_version": _core.version(),
        "fn": result.fn,
        "kind": result.kind,
        "title": result.title,
        "plots": result.plots,
        "norm": result.norm,
    }
    return {k: v for k, v in out.items() if v not in (None, [])}


def write_result(result, path):
    pieces = ["{"]
    pieces += [f"{text(k)}:{value(v)},\n" for k, v in head(result).items()]
    pieces.append('"value":')
    write_node(result.node, pieces.append)
    pieces.append("}\n")
    try:
        data = "".join(pieces).encode("utf-8")
    except UnicodeEncodeError:
        raise InputError("Text that is not valid Unicode can't be written as JSON.") from None

    # Under another name first, so that a file is complete or absent.
    path = os.path.realpath(os.fsdecode(path))
    if path.endswith(".gz"):
        data = gzip.compress(data, mtime=0)
    part = os.path.join(os.path.dirname(path), f".mieco-{uuid.uuid4().hex}")
    try:
        with open(part, "xb") as f:
            f.write(data)
        os.replace(part, path)
    except BaseException:
        if os.path.exists(part):
            os.unlink(part)
        raise


# ---------------------------------------------------------------- reading


def read_result(path):
    """Read a result file: one that R's mieco, its command line or :meth:`Result.save` wrote.

    Gzipped or not, whatever its name.
    """
    name = os.fsdecode(path)
    with open(path, "rb") as f:
        data = f.read()
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)

    def refuse(what):
        raise ValueError(what)

    def members(pairs):
        out = dict(pairs)
        if len(out) < len(pairs):
            refuse("a name is used twice in an object")
        return out

    try:
        # (Every number is a float at first: int() would lose the sign of -0.)
        doc = json.loads(data.decode("utf-8-sig"), object_pairs_hook=members, parse_int=float, parse_constant=refuse)
    except ValueError as e:
        raise InputError(f'The file "{name}" is not valid JSON: {e}.') from None
    if not isinstance(doc, dict) or "mieco_result" not in doc:
        raise InputError(f'The file "{name}" is JSON, but not a result file of mieco.')
    version = doc["mieco_result"]
    if not isinstance(version, float) or version > VERSION:
        raise InputError(
            f'The result file "{name}" has version {number(version) if isinstance(version, float) else version} of the format, '
            f"which a later mieco wrote: this one reads version {VERSION}."
        )
    try:
        node = read_node(doc.pop("value"))
    except InputError:
        raise
    except (KeyError, TypeError, ValueError, IndexError, AttributeError, OverflowError) as e:
        raise InputError(f'The result file "{name}" is damaged ({type(e).__name__}: {e}).') from None
    return Result(node, doc)


SPECIAL = {None: NA, "NaN": float("nan"), "Inf": float("inf"), "-Inf": float("-inf")}


def read_node(x):
    type = x["type"]
    if type not in CODES:
        raise InputError(f'The result file is damaged: a value has the unknown type "{type}".')
    if type == "null":
        return Node("null")

    if type in ("formula", "language"):
        out = Node(type, [x["text"]])
    elif type == "list":
        out = Node(type, [read_node(v) for v in x["values"]])
    elif type == "string":
        out = Node(type, check_text(x["values"]))
    elif "base64" in x:
        out = Node(type, np.frombuffer(base64.b64decode(x["base64"], validate=True), "<f8").astype(np.float64))
    elif type == "double":
        # One by one: an array made of floats keeps every bit.
        out = Node(type, np.array([v if isinstance(v, float) else SPECIAL[v] for v in x["values"]], np.float64))
    else:
        out = Node(type, read_integers(x["values"], bool if type == "logical" else float))

    attrs = out.attrs
    if "dim" in x:
        attrs["dim"] = Node("integer", read_integers(x["dim"], float))
        if np.prod(out.dim, dtype=np.int64) != len(out):
            raise InputError("The result file is damaged: a table has the wrong number of values.")
    if "dimnames" in x:
        attrs["dimnames"] = Node("list", [Node("null") if d is None else strings(check_text(d)) for d in x["dimnames"]])
        if "axes" in x:
            attrs["dimnames"].attrs["names"] = strings(check_text(x["axes"]))
    if "names" in x:
        if len(x["names"]) != len(out):
            raise InputError("The result file is damaged: the names and the values differ in number.")
        attrs["names"] = strings(check_text(x["names"]))
    if "levels" in x:
        attrs["levels"] = strings(check_text(x["levels"]))
    for name, a in x.get("attributes", {}).items():
        attrs[name] = read_node(a)
    rows = x.get("row_names")
    if rows is not None:
        attrs["row.names"] = strings(check_text(rows)) if isinstance(rows, list) else integers(np.arange(1, int(rows) + 1))
    if "class" in x:
        attrs["class"] = strings(check_text(x["class"]))
    return out


def read_integers(values, kind):
    if not all(v is None or isinstance(v, kind) for v in values):
        raise ValueError("a value is not of its type")
    out = np.array([NA_INT if v is None else int(v) for v in values], np.int64)
    if out.size and (out.max() > 2**31 - 1 or out.min() < NA_INT):
        raise ValueError("an integer is beyond 32 bits")
    return out.astype(NUMERIC["integer"])


def check_text(values):
    if not isinstance(values, list) or not all(v is None or isinstance(v, str) for v in values):
        raise ValueError("a value is not text")
    return values
