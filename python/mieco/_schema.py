# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""What mieco's functions take and give, the check of a call, and the state of a form.

These are the core's (``src/core/mi_schema.h``), as they are of R's
``mieco_schema()``, ``mieco_check()`` and ``mieco_resolve()``, whose help says what every
field means.
"""

import functools
import json
import keyword
import math
from importlib import resources
from typing import Any, Dict, List, Mapping, Optional, Sequence

from . import _convert
from ._errors import InputError
from ._node import Node, named_list, strings
from ._options import options
from ._result import Dataset

# The fields that can hold several values: lists, also when they hold one.
SEVERAL = frozenset(
    "class kind plots parts values choices forms methods made_by choices_not aliases settings default_settings colors "
    "shared_axes is not some none one_of any_of requires forbids columns levels features samples".split()
)
# Of these, those that are one value in some places: `class` of an argument, a condition and a column, ...
ONE = {("model", "columns"), ("argument", "class"), ("condition", "class"), ("choice", "values"), ("choice", "kind")}
# Those that hold something for each name: of a level, a plot, a kind of result.
BY_NAME = frozenset(["levels", "left_out", "plots"])

# The fields of a summary of the data, by which it is told from a table of columns.
SUMMARY = frozenset("columns features tips ranks n_samples n_features tree values keys".split())


def plain(node: Node, field: str = "", of: str = "") -> Any:
    """A node as Python's own objects, as JSON has them: dicts, lists, text, numbers, True and None."""
    if node.type == "null":
        return None
    if node.type == "list":
        if "names" not in node.attrs:
            if not node.values:
                return []
            inside = {"params": "argument", "args": "argument", "choices": "choice"}.get(field, "condition" if field in CONDITIONS else "")
            return [plain(v, "", inside) for v in node.values]
        if field in BY_NAME:  # (Its names are the user's, or methods', and no fields.)
            return {name: plain(v) for name, v in zip(node.names, node.values)}
        # (`needs` of a choice is no choice.)
        inside = {"default_columns": "condition", "model": "model"}.get(field, "" if field else of)
        return {name: plain(v, name, inside) for name, v in zip(node.names, node.values)}
    values = node.values if node.type == "string" else node.values.tolist()
    if node.type == "logical":
        values = [None if v not in (0, 1) else bool(v) for v in values]
    if len(values) == 1 and (field not in SEVERAL or (of, field) in ONE):
        return values[0]
    return list(values)


CONDITIONS = frozenset(["when", "any", "one_of", "any_of", "requires", "forbids", "one_figure"])


def ask(name: str, /, **args: Any) -> Node:
    from . import _call

    return _call.ask(name, **args)


@functools.lru_cache(maxsize=None)
def names() -> Sequence[str]:
    return tuple(ask(".schema_functions").values)


def known(fn: str) -> bool:
    """Whether mieco has the function, in R at least."""
    return fn in names()


# The command that is no function, whose entry the core gives by its name alone: `mieco predict`,
# which is Result.predict() here.
COMMANDS = ("predict",)


def described(fn: str) -> bool:
    return known(fn) or fn in COMMANDS


@functools.lru_cache(maxsize=None)
def entry(fn: str) -> Dict[str, Any]:
    return plain(ask(".schema", fn=fn))


@functools.lru_cache(maxsize=None)
def arguments(fn: str) -> Optional[Dict[str, Dict[str, Any]]]:
    """The function's arguments by name, in order; None for a function that the schema doesn't have."""
    if not known(fn):
        return None
    out = {p["name"]: p for p in entry(fn)["params"]}
    # `...` that takes some of another function's (the forest's settings of feature_volatility()): these, in its place.
    dots = out.get("...", {})
    if "via" in dots and "choices" in dots:
        del out["..."]
        own, default = {p["name"]: p for p in entry(dots["via"])["params"]}, dots.get("default", {})
        out.update({name: {**own[name], **({"default": default[name]} if name in default else {})} for name in dots["choices"]})
    return out


def takes_words(spec: Mapping[str, Any]) -> bool:
    """Whether an argument takes numbers and words, as ``max_features`` does: 0.3, ``"sqrt"``, or several of either."""
    forms = {spec.get("type"), *(spec.get("forms") or ())}
    return bool(spec.get("choices")) and not forms.isdisjoint(("number", "integer"))


def kinds(fn: str) -> List[str]:
    return entry(fn)["returns"].get("kind", []) if known(fn) else []


def draws(fn: str) -> bool:
    """Whether the function draws a figure: of those that Python can run, one that draws what it makes of a table."""
    return known(fn) and bool(entry(fn)["returns"].get("figure"))


def python_name(name: str) -> str:
    """R's name of an argument as Python can write it: lambda_, na_rm."""
    name = name.replace(".", "_")
    return name + "_" if keyword.iskeyword(name) else name


@functools.lru_cache(maxsize=None)
def document() -> Dict[str, Any]:
    """The schema as a file (``inst/schema/schema.json``), with the registries and the references that they cite."""
    return json.loads((resources.files(__package__) / "schema.json").read_text(encoding="utf-8"))


# ---------------------------------------------------------------- the three functions


def schema(fn: Optional[str] = None) -> Dict[str, Any]:
    """What a function of mieco's takes and gives, for programs: a web form, say.

    ``mieco.schema("permanova")`` is a dict: what the function ``returns``, its arguments
    (``params``: each its ``name``, ``type``, ``desc``, ``default``, ``choices``, limits, the
    conditions under which it applies, ...), the ``rules`` between them, and what it
    ``needs`` of the data. Without ``fn``, a dict of them all by name, those that only R
    runs among them. It is what R's ``mieco_schema()`` gives, whose help describes every
    field; those that can hold several values are lists, and R's NULL and NA are None.
    ``schema_version`` changes when a field does. ``"predict"``, by its name alone, describes the
    command ``mieco predict``, and :meth:`mieco.Result.predict`: ``kinds`` has the arguments for
    each kind of model.

    >>> import mieco
    >>> entry = mieco.schema("bray")
    >>> [p["name"] for p in entry["params"]][:3]
    ['counts', 'margin', 'norm']
    """
    if fn is None:
        return {name: value for name, value in plain(ask(".schema")).items()}
    if not described(fn):
        raise InputError(f"`{fn}` is not a function that mieco.schema() describes: see `list(mieco.schema())`.", arg="fn")
    return plain(ask(".schema", fn=fn))


def in_range(value: Any) -> Any:
    """An integer beyond the core's as a float, which it refuses in its own words."""
    if isinstance(value, int) and not -(2**31) < value < 2**31:
        return float(value) if abs(value) < 2**1023 else math.copysign(math.inf, value)
    if type(value) in (list, tuple):
        return [in_range(v) for v in value]
    if type(value) is dict:
        return {k: in_range(v) for k, v in value.items()}
    return value


def data_node(data: Any) -> Optional[Node]:
    if data is None:
        return None
    if isinstance(data, Mapping) and data and set(data) <= SUMMARY:
        return _convert.argument("data", dict(data))
    if isinstance(data, Dataset):  # Its metadata, and which columns its keys name.
        parts, roles = data._part("data"), data._part("roles")
        keys = strings([]) if roles.type == "null" else roles
        return named_list({"keys": keys}) if parts.type == "null" else Node(parts.type, parts.values, {**parts.attrs, ".keys": keys})
    return _convert.argument("data", data, _convert.metadata)


def request(what: str, fn: str, args: Any, data: Any, kind: Any, supplies: Any, labels: Any) -> Dict[str, Any]:
    from . import _call

    if not isinstance(fn, str) or not described(fn):
        raise InputError(f"`{fn}` is not a function that mieco.schema() describes: see `list(mieco.schema())`.", arg="fn")
    entry_ = entry(fn)
    listed = [entry_, *entry_.get("kinds", {}).values()]
    specs = {p["name"]: p for e in listed for p in e.get("params", e.get("args", []))}
    if "params" in entry_:
        specs.update(arguments(fn) or {})  # (Those in place of its `...` too.)
    own = {python_name(name): name for name in specs}
    given = {own.get(name, name): value for name, value in dict(args or {}).items()}
    both = {name for name, value in given.items() if takes_words(specs.get(name, {})) and _convert.both(value)}
    read = {name: _convert.argument(name, in_range(value), (lambda x: _convert.typed(x, None, True)) if name in both else None) for name, value in given.items()}
    nodes = {"fn": strings([fn]), "args": named_list(read)}
    more = {"kind": kind, "supplies": supplies, "labels": labels}
    nodes.update({name: _convert.argument(name, value) for name, value in more.items() if value is not None})
    if data is not None:
        nodes["data"] = data_node(data)
    if options.key_defaults is not None:
        nodes["key_defaults"] = _convert.argument("key_defaults", options.key_defaults)
    out = plain_answer(_call.finish(what, _call.run_core(what, nodes)))
    same = out.pop(".same")
    if out["args"] is not None:
        for name in same:
            out["args"][name] = given[name]
    return out


def argument(node: Node) -> Any:
    """The value of an argument: text with names (colours by what they are of) is a dict."""
    return dict(zip(node.names or [], node.values)) if node.type == "string" and "names" in node.attrs else plain(node)


def plain_answer(node: Node) -> Dict[str, Any]:
    out = {}
    for name, value in zip(node.names, node.values):
        if name == ".same":
            out[name] = list(value.values)
        elif name == "args":  # (Values, not fields.)
            out[name] = None if value.type == "null" else {k: argument(v) for k, v in zip(value.names or [], value.values)}
        elif name == "choices":
            out[name] = {arg: {k: plain(v) for k, v in zip(each.names or [], each.values)} for arg, each in zip(value.names or [], value.values)}
        elif name == "params":
            out[name] = {arg: plain(each) for arg, each in zip(value.names or [], value.values)}
        else:
            out[name] = plain(value)
    return out


def check(
    fn: str,
    args: Optional[Mapping[str, Any]] = None,
    data: Any = None,
    kind: Any = None,
    supplies: Optional[Sequence[str]] = None,
    labels: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """Check the arguments of a call without running it: their types, limits, choices, and what the data can say.

    ``args`` is a dict of the arguments, without those that hold tables or results. ``data``
    is the metadata (a DataFrame, or a dict of columns; or a :class:`mieco.Dataset`, whose keys
    stand for arguments that are left out when ``mieco.options.key_defaults`` is on), or a summary of the data as R's
    ``mieco_data()`` makes it (a dict of ``columns``, ``n_samples``, ``features``,
    ``tree``, ``values``, ``keys``, ...). ``kind`` is the result that a ``plot_*`` function draws, or
    the model that ``"predict"`` reads, or its kinds; ``supplies`` names the arguments that the call will have besides; and
    ``labels`` are a form's words for the arguments. See R's ``?mieco_check``.

    Returns the arguments as the function reads them (a method's id for its name). Raises
    :class:`mieco.InputError` with the first problem, whose ``arg`` and ``code`` say
    what it is about and what it is, and whose ``problems`` has them all.

    >>> import mieco
    >>> mieco.check("dist_test", {"test": "adonis", "groups": "site"})
    {'test': 'permanova', 'groups': 'site'}
    """
    out = request(".check", fn, args, data, kind, supplies, labels)
    if not out["ok"]:
        first = out["problems"][0]
        raise InputError(
            first["message"], first["arg"], columns=first.get("columns"), code=first["code"], levels=first.get("levels"),
            features=first.get("features"), problems=out["problems"],
        )
    return out["args"]


def resolve(
    fn: str,
    args: Optional[Mapping[str, Any]] = None,
    data: Any = None,
    kind: Any = None,
    supplies: Optional[Sequence[str]] = None,
    labels: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """The state of a form: which arguments apply for the choices made so far, and every problem.

    The arguments are those of :func:`mieco.check`. Returns a dict: ``ok``; ``args`` (when ok, as
    :func:`mieco.check` gives them); ``problems`` (each its ``arg``, ``message``, ``type`` and
    ``code``, and the ``columns``, ``levels`` or ``features`` concerned); ``notes``;
    ``params`` (by argument: whether it is ``active``, ``why`` not, whether it is
    ``required``, its ``default``); and ``choices`` (by argument and choice: why the data or
    the other arguments rule it out, or None). See R's ``?mieco_resolve``.

    >>> import mieco
    >>> form = mieco.resolve("da_test", {"test": "deseq2"}, {"values": "proportions"})
    >>> [(p["arg"], p["code"]) for p in form["problems"]]
    [('groups', 'missing'), ('test', 'data_values')]
    """
    return request(".resolve", fn, args, data, kind, supplies, labels)

