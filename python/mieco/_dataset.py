# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Files: studies, from a moxi file, a BIOM table, or objects, and results, which are moxi files
too (plans/core_moxi.md, 3 and 4). The core reads and writes all of them."""

import gzip
import os
import time
import uuid
from importlib import resources
from typing import Any, Mapping, Optional

from . import _convert
from ._call import OK, ask, binding, run_core
from ._errors import InputError
from ._node import Node, is_sparse, unpack
from ._result import Dataset, Path, Result
from ._types import Counts, Metadata

GZIP = b"\x1f\x8b"
HDF5 = b"\x89HDF\r\n\x1a\n"


def file_time():
    """The time that a file says it was written, in microseconds since 1970: now, or
    that of SOURCE_DATE_EPOCH, where output has to be the same on every run."""
    epoch = os.environ.get("SOURCE_DATE_EPOCH", "")
    return (float(epoch) if epoch.isdecimal() else float(int(time.time()))) * 1e6


def write_file(path, make):
    """Complete or absent: ``make`` writes a file of another name in the same folder. Gzipped by its name."""
    path = os.path.realpath(os.fsdecode(path))
    part = os.path.join(os.path.dirname(path), f".mieco-{uuid.uuid4().hex}")
    try:
        make(part)
        if path.endswith(".gz"):
            with open(part, "rb") as f:
                data = gzip.compress(f.read(), mtime=0)
            with open(part, "wb") as f:
                f.write(data)
        os.replace(part, path)
    except BaseException:
        if os.path.exists(part):
            os.unlink(part)
        raise


def unpacked(path, read):
    """``read(path)``, of a file that is gzipped a copy that isn't."""
    with open(path, "rb") as f:
        if f.read(2) != GZIP:
            return read(os.fsdecode(path))
    part = None
    try:
        with gzip.open(path) as f:
            data = f.read()
        import tempfile

        with tempfile.NamedTemporaryFile(delete=False, suffix=".moxi") as f:
            part = f.name
            f.write(data)
        return read(part)
    except (OSError, EOFError) as e:
        if isinstance(e, InputError):
            raise
        raise InputError(f'The file "{os.fsdecode(path)}" is gzipped, and damaged or not complete.') from None
    finally:
        if part is not None and os.path.exists(part):
            os.unlink(part)


def handle(**args):
    return Dataset(_node=ask(".dataset", **args))


def example() -> Dataset:
    """A small study, made up, for trying things: 12 people on one of two diets, three visits each.

    30 genera, with their taxonomy and a tree. The help's examples run on it.

    >>> import mieco
    >>> study = mieco.example()
    >>> study.data[["diet", "subject", "day", "ph"]].head(3)
               diet subject  day    ph
    P01d00  control     P01    0  7.18
    P01d07  control     P01    7  7.01
    P01d14  control     P01   14  7.07
    """
    with resources.as_file(resources.files(__package__) / "example.moxi") as path:
        return read_moxi(path)


def read_moxi(path: Path, matrix: Optional[str] = None, sparse: bool = False) -> Dataset:
    """Read a moxi file (https://github.com/cmmr/moxi): a :class:`mieco.Dataset` of one of its matrices.

    ``matrix`` names the one, where the file has several and none that is to be used
    by default. ``sparse``: keep a matrix that is stored as sparse so, and what is made of it.
    """
    name = os.fsdecode(path)
    return unpacked(path, lambda own: handle(file=name, path=own, matrix=matrix, sparse=True if sparse else None))


def read_biom(path: Path, sparse: bool = False) -> Dataset:
    """Read a table of the BIOM format, JSON (BIOM 1.0) or text: a :class:`mieco.Dataset`.

    The metadata of the samples and the taxonomy of the features come with the
    counts. BIOM 2 is HDF5, and refused: ``biom convert --to-json`` makes a file that is read.
    """
    name = os.fsdecode(path)
    with open(path, "rb") as f:
        data = f.read()
    if data[:2] == GZIP:
        try:
            data = gzip.decompress(data)
        except (OSError, EOFError):
            raise InputError(f'The file "{name}" is gzipped, and damaged or not complete.') from None
    if data[:8] == HDF5:
        raise InputError(f'The file "{name}" is BIOM 2.x, which is HDF5 and not supported; convert it with `biom convert --to-json` first.')
    try:
        text = data.decode("utf-8-sig")
    except UnicodeDecodeError:
        raise InputError(f'The file "{name}" is not in UTF-8.') from None
    if "\0" in text:
        raise InputError(f'The file "{name}" is not a text file.')
    return handle(text=text, file=name, arg="file", label="`path`", sparse=True if sparse else None)


def read_result(path: Path) -> Result:
    """Read a result file: one that R's mieco, its command line or :meth:`Result.save` wrote.

    It is a moxi file with the study that the result was made from, which
    :func:`read_moxi` reads. Gzipped or not, whatever its name.
    """
    name = os.fsdecode(path)
    with open(path, "rb") as f:
        data = f.read()
    kind = data[:5] == b"\x89MOXI" or data[:2] == GZIP
    done = unpacked(path, lambda own: ask(".read_result", file=name, path=own)) if kind else None
    if done is None or not done.get("is_result").values[0]:
        raise InputError(f'The file "{name}" is not a result file of mieco.')
    call = done.get("call")
    return Result(done.get("value"), file=data, call=None if call.type == "null" else call.values[0])


def save_result(result, path, study):
    if study is None and result._file is not None:
        # As it was read, to the byte.
        data = gzip.decompress(result._file) if result._file[:2] == GZIP else result._file

        def make(part):
            with open(part, "xb") as f:
                f.write(data)

        return write_file(path, make)
    if study is not None and not isinstance(study, Dataset):
        raise TypeError("save(): `study` must be a mieco.Dataset.")
    date, given = file_time(), None if study is None else study.node
    text, references = methods_of(result.node)
    more = {"study": given, "methods": text, "references": references}
    write_file(path, lambda part: ask(".write_result", x=result.node, out=part, date=date, duration=result._took, binding=binding(), **more))


def methods_of(node):
    """What methods_text() says of a result, and what that cites, by key; None of one that has no
    history, or whose history can't be told: its file is written without, as the command line's is."""
    info = node.attrs.get(".mieco")
    history = None if info is None else info.get("history")
    if history is None or not len(history):
        return None, None
    done = run_core("methods_text", {"x": Node("list", [], {".mieco": info})})  # (Of a result, only its record is read.)
    if done[0] != OK:
        return None, None
    said = unpack(done[1])
    text, keys = list(said.values), said.names
    return text[0], Node("string", text[1:], {"names": Node("string", keys[1:])}) if len(text) > 1 else None


def write_biom(
    counts: Counts, path: Path, data: Optional[Metadata] = None, taxonomy: Any = None, format: str = "json", margin: int = 1
) -> None:
    """Write a table of counts in the BIOM format: ``"json"``, or ``"table"``, the classic table of text.

    ``counts`` is a :class:`mieco.Dataset`, whose metadata and taxonomy are written with it,
    or any table that mieco's functions take, with ``data`` and ``taxonomy`` as for a Dataset. A name that
    ends in ``.gz`` makes a gzipped file.
    """
    if not isinstance(counts, Dataset):
        counts = Dataset(counts, data=data, taxonomy=taxonomy, margin=margin)
    elif data is not None or taxonomy is not None:
        raise TypeError("write_biom(): `data` and `taxonomy` are those of the dataset.")
    save(counts, path, {"json": "json", "table": "table"}.get(format) or bad_format(format))


def bad_format(format):
    raise InputError(f'`format` must be "json" or "table", not {format!r}.', arg="format")


def keys_node(keys):
    """Names of columns by what they are for; the core checks them."""
    if not isinstance(keys, Mapping):
        raise TypeError('`keys` must be a dict, such as {"subject": "patient", "time": "day"}.')
    return Node("string", [str(v) for v in keys.values()], {"names": Node("string", [str(k) for k in keys])}) if keys else None


def save(dataset, path, to, keys=None):
    began = time.perf_counter()
    date, keys = file_time(), None if keys is None else keys_node(keys)
    if to == "moxi":
        def convert(part):
            ask(".convert", x=dataset.node, to="moxi", out=part, date=date, keys=keys, binding=binding(), duration=time.perf_counter() - began)

        write_file(path, convert)
    else:
        text = ask(".convert", x=dataset.node, to=to, date=date).values[0].encode("utf-8")

        def make(part):
            with open(part, "xb") as f:
                f.write(text)

        write_file(path, make)


def taxonomy_node(x):
    """Ranks by feature as a matrix of text: a DataFrame, or an array with a list of names."""
    node = _convert.matrix(x)[0] if not _convert.is_frame(x) else None
    if node is None:
        text = [[None if v is None or v != v else str(v) for v in row] for row in x.astype(object).to_numpy().tolist()]
        rows, cols = _convert.index_names(x.index), [str(c) for c in x.columns]
        flat = [text[i][j] for j in range(len(cols)) for i in range(len(text))]
        node = Node("string", flat, {"dim": _convert.integers([len(text), len(cols)])})
        node.attrs["dimnames"] = Node("list", [_convert.null() if rows is None else _convert.strings(rows), _convert.strings(cols)])
    return node


def named(node, samples, features, margin):
    """A table with the names of its samples and features, where these are given."""
    if samples is None and features is None:
        return node
    sparse = is_sparse(node)
    dim = [int(k) for k in node.get("Dim").values] if sparse else node.dim
    if dim is None or len(dim) != 2:
        raise InputError("`samples` and `features` name the rows and columns of a table.", arg="counts")
    has = node.get("Dimnames") if sparse else node.attrs.get("dimnames")
    names = list(has.values) if has is not None else [_convert.null(), _convert.null()]
    for what, given, k in (("samples", samples, 0), ("features", features, 1)):
        k = k if margin == 1 else 1 - k
        if given is None:
            continue
        if len(given) != dim[k]:
            raise InputError(f"`{what}` has {len(given)} names, and the table {dim[k]} {what}.", arg=what)
        names[k] = _convert.strings(str(v) for v in given)
    names = Node("list", names)
    if sparse:
        values = [names if name == "Dimnames" else v for name, v in zip(node.names, node.values)]
        return Node("list", values, node.attrs)
    return Node(node.type, node.values, {**node.attrs, "dimnames": names})


def make(counts, data, taxonomy, tree, matrix, margin, samples=None, features=None, keys=None):
    if counts is None:
        raise InputError("`counts` is required: the table of the study.", arg="counts")
    table = named(_convert.argument("counts", counts, lambda x: _convert.matrix(x)[0]), samples, features, margin)
    args = {"counts": table, "margin": int(margin), "matrix": matrix, "sparse": True if is_sparse(table) else None}
    if data is not None:
        args["data"] = _convert.argument("data", data, _convert.metadata)
    if keys is not None:
        args["keys"] = keys_node(keys)
    if taxonomy is not None:
        args["taxonomy"] = _convert.argument("taxonomy", taxonomy, taxonomy_node)
    if tree is not None:
        if isinstance(tree, (Result, Node)):
            args["tree"] = _convert.node(tree)
        else:
            args["tree"] = ask("read_tree", newick=_convert.argument("tree", tree, _convert.newick))
    return ask(".dataset", **args)


def parts(dataset):
    return ask(".dataset_parts", x=dataset.node)
