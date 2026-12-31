# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Writes python/mieco/_functions/: a function of the Python package for each of the core's.

    python data-raw/bindings/python_functions.py [--check]

Signatures, types and help come from the schema and R's help pages, and the
examples from calls.py. ``--check`` writes nothing, and fails if a file is not
what it would write (python/tests/test_functions.py does the same). Run it
after a change of the schema, of the help, or of which functions are native.
"""

import json
import re
import sys
import textwrap

import calls
import common
from common import Text, arguments, entry, kinds, native, pages, parts, reference_parts, schema, title

FOLDER = "python/mieco/_functions"
HEAD = """\
# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written by data-raw/bindings/python_functions.py: do not edit by hand.

"""
R_HELP = "https://cmmr.github.io/mieco/reference/"

# Native, and with no command, so not in the C program's list.
MORE = ("read_tree",)
KEYWORDS = {"lambda"}


def functions():
    return sorted({*native(), *MORE})


def python_name(name):
    name = name.replace(".", "_")
    return name + "_" if name in KEYWORDS else name


# ---------------------------------------------------------------- types

# A type of the schema as an alias of python/mieco/_types.py, or a type.
TYPES = {
    "counts": "Counts",
    "metadata": "Metadata",
    "dist": "Distances",
    "tree": "Tree",
    "result": "Result",
    "ordination": "Matrix",
    "alpha": "Alpha",
    "table": "Table",
    "matrix": "Matrix",
    "samples": "Samples",
    "columns": "Columns",
    "column_sets": "Mapping[str, Union[str, Sequence[str]]]",
    "features": "Features",
    "levels": "Columns",
    "rank": "Samples",
    "model": "str",
    "formula": "str",
    "string": "str",
    "integer": "int",
    "number": "float",
    "logical": "bool",
    "values": "Values",
    "list": "Union[float, Sequence[Any], Mapping[str, Any]]",
    "function": "Callable[[int, int], Any]",
}
BLOCKS = "Union[Sequence[Counts], Mapping[str, Counts]]"  # several tables of the same samples
NAMED = "Mapping[str, str]"  # colours by name
WORDS = {
    "Counts": "table (array, DataFrame or sparse matrix) or Dataset",
    "Metadata": "DataFrame, dict of columns or Dataset",
    "Distances": "Result or square array",
    "Tree": "Result, Newick text or a path, or Dataset",
    "Matrix": "Result or array",
    "Alpha": "Result, one value per sample, or a table with a column per metric",
    "Table": "DataFrame or array",
    "Samples": "name of a column of the metadata, or one value per sample",
    "Columns": "str or list of str",
    "Features": "names or positions of features",
    "Values": "array",
    "Result": "Result",
    TYPES["column_sets"]: "dict of formulas or lists of columns",
    TYPES["list"]: "one value, or a list or dict of them",
    BLOCKS: "list or dict of tables",
    NAMED: "a dict of them by name",
    TYPES["function"]: "function of two positions",
}


def choices(a):
    return [c for c in a.get("choices", []) if c is not None]


def types_of(a):
    """The argument's types, in the order that they are shown."""
    out = []
    for type in [a["type"], *a.get("forms", [])]:
        if type == "choice":
            continue
        if type == "object":
            continue
        out.append(BLOCKS if type == "list" and a["name"] == "counts" else NAMED if type == "list" and a["type"] == "string" else TYPES[type])
    if a["name"] == "x" and a["type"] == "object" and not out:
        out.append("Any")
    return list(dict.fromkeys(out))


def many(a):
    """Whether the argument takes several plain values."""
    return a["type"] in ("integer", "number", "string", "choice", "logical", "features") and a.get("max_n") != 1


def annotation(a):
    found = types_of(a)
    c = choices(a)
    plain = [t for t in found if t in ("int", "float", "str", "bool")]
    if c and "str" not in found:
        # A method by its name also goes by others (`aliases`), so any text will do.
        if a.get("from") or len(c) > 12:
            found.insert(0, "str")
            plain.insert(0, "str")
        else:
            literal = f"Literal[{', '.join(quoted(v) for v in c)}]"
            found.insert(0, literal)
            plain.insert(0, literal)
    if a.get("auto") and "str" not in found and "auto" not in c:
        found.append('Literal["auto"]')
    if many(a) and plain:
        # (Numbers and words in one list: [0.3, "sqrt"].)
        both = c and "str" not in plain and len(plain) > 1
        found += [f"Sequence[Union[{', '.join(plain)}]]"] if both else [f"Sequence[{t}]" for t in plain]
    if "null" in a or ("default" in a and a["default"] is None and not a.get("default_expr")):
        found.append("None")
    return found[0] if len(found) == 1 else f"Union[{', '.join(found)}]"


def steps(v):
    """Whether these are many even steps, such as 0.1, 0.2, ..., 0.9."""
    return isinstance(v, list) and len(v) > 6


def default(a):
    """The default as Python's source; DEFAULT is one that the core works out, or a long one."""
    if a.get("required") or a.get("default_expr") or steps(a.get("default")):
        return "DEFAULT"
    v = a.get("default")
    if isinstance(v, list):
        return f"({', '.join(quoted(number(x)) for x in v)}{',' if len(v) == 1 else ''})"
    return quoted(number(v))


def quoted(v):
    return json.dumps(v, ensure_ascii=False) if isinstance(v, str) else repr(v)


def number(v):
    if v == "Inf":
        return Inf()
    return float(f"{v:.15g}") if isinstance(v, float) else v


class Inf:
    def __repr__(self):
        return 'float("inf")'


# ---------------------------------------------------------------- help


def words(s):
    """What is in code font, from R's words to Python's."""
    s = re.sub(r"\bNULL\b", "None", s)
    s = re.sub(r"\bTRUE\b", "True", s)
    s = re.sub(r"\bFALSE\b", "False", s)
    s = re.sub(r"\b(\d+)L\b", r"\1", s)
    s = re.sub(r"as\.data\.frame\([a-z]*, part = (['\"][a-z_]+['\"])\)", r"to_frame(\1)", s)
    s = re.sub(r"as\.data\.frame\([a-z]*, part = \)", "to_frame(part)", s)
    s = re.sub(r"as\.data\.frame\([a-z]*\)", "to_frame()", s)
    s = re.sub(r"attr\(([a-z_]+), (['\"][\w.]+['\"])\)", r"\1.attrs[\2]", s)
    s = re.sub(r"\bc\(((?:'[^']*'|\"[^\"]*\"|-?[\d.]+)(?:, *(?:'[^']*'|\"[^\"]*\"|-?[\d.]+))*)\)", r"[\1]", s)
    if '"' not in s and s.count("'") % 2 == 0:
        s = s.replace("'", '"')
    return re.sub(r"^([a-z_]+) = ([^=]+)$", r"\1=\2", s)


def prose(text):
    """The schema's text, whose code is between backticks."""
    return re.sub(r"`([^`]+)`", lambda m: f"`{words(m[1])}`", text)


def wrap(text, indent="", width=100):
    """Paragraphs, lists and code of Text, wrapped."""
    out = []
    for block in text.split("\n\n"):
        if out:
            out.append("")
        if block.startswith("    "):
            out += [(indent + line).rstrip() for line in block.splitlines()]
            continue
        for line in block.splitlines():
            m = re.match(r"(?:[-*] |\d+\. )?", line)
            out += textwrap.wrap(
                line, width, initial_indent=indent, subsequent_indent=indent + " " * len(m[0]), break_long_words=False, break_on_hyphens=False
            )
    return out


def describe(a):
    """An argument's type in words."""
    c = choices(a)
    out = []
    if 0 < len(c) <= 20:
        out.append("{" + ", ".join(f'"{v}"' if isinstance(v, str) else str(v) for v in c) + "}")
    elif c:
        out.append("str")
    out += [WORDS.get(t, t) for t in types_of(a) if not (c and t == "str")]
    if a.get("auto") and "auto" not in c:
        out.append('"auto"')
    if many(a) and a["type"] != "features":
        out.append("or several")
    text = " or ".join(out).replace(" or or ", ", or ") or "object"
    if a.get("required"):
        return text
    if a.get("default_expr") or steps(a.get("default")):
        return text + ", optional"
    return f"{text}, default {default(a)}"


def limits(a):
    """The limits that the text might not say."""
    lo, hi = a.get("min"), a.get("max")
    lo = None if isinstance(lo, (int, float)) and lo <= -(2**31) + 1 else lo
    hi = None if isinstance(hi, (int, float)) and hi >= 2**31 - 1 else hi
    if a["type"] not in ("integer", "number") or (lo is None and hi is None):
        return ""
    s = lambda v: f"{number(v):g}" if not isinstance(number(v), Inf) else "infinity"  # noqa: E731
    low = None if lo is None else f"above {s(lo)}" if a.get("exclusive_min") else f"at least {s(lo)}"
    high = None if hi is None or hi == "Inf" else f"below {s(hi)}" if a.get("exclusive_max") else f"at most {s(hi)}"
    said = " and ".join(x for x in (low, high) if x)
    return f"{said[0].upper()}{said[1:]}." if said else ""


def parameter(name, a):
    # ("Input Types" is a part of R's help, of R's objects.)
    text = prose(re.sub(r",? or any of the objects listed under Input Types|; see Input Types", "", a.get("desc", "")))
    more = []
    if a.get("null"):
        said = re.sub(r"^Default: `NULL`[:,.] *", "", a["null"])
        said = "" if said in a["desc"] else said
        more.append(prose(said) if said.startswith("`") else f"`None`: {prose(said)}")
    if a.get("auto") and a["auto"] not in a["desc"]:
        more.append(prose(a["auto"]) if "auto" in a["auto"][:12] else f'`"auto"`: {prose(a["auto"])}')
    if common.by_key(name):
        # (R's help says it of a moxi file.)
        text = re.sub(r" *With `?mieco_key_defaults`? on, [^.]*\.", "", text)
        more = [re.sub(r" *With `?mieco_key_defaults`? on, [^.]*\.", "", m) for m in more]
        key = {"subjects": '`keys["subject"]`', "plots": '`keys["subject"]`', "batch": '`keys["batch"]`', "neg": "`samp_category`, if that has a negative control"}
        key = key.get(name, '`keys["time"]`')
        more.append(("Required, but with" if a.get("required") else "With") + f" `mieco.options.key_defaults` on, a Dataset's {key} when left out.")
    if a.get("default_note"):
        more.append("Default: " + prose(a["default_note"]))
    elif steps(a.get("default")):
        d = [f"{number(v):g}" for v in a["default"]]
        more.append(f"Default: {d[0]}, {d[1]}, ..., {d[-1]}.")
    elif a.get("default_expr", "").startswith("attr("):
        more.append(f"Default: that of `{a['default_expr'][5:].split(',')[0]}`.")
    more.append(limits(a))
    for m in more:
        if m and m != "`None`: " and m.rstrip(".") not in text:
            text += " " + m
    if a["name"] == "cpus":
        text = "How many threads to use, by default all the cores that the process may use. The results are the same for any number."
    return " ".join(text.split())


def returns(fn):
    page = pages().get(fn, {})
    kind, p = kinds(fn), parts(fn)
    if common.draws(fn):
        text = re.sub(r"^Invisibly, (.)", lambda m: m[1].upper(), Text(words).paragraphs(page.get("value", [])))
        return ["Figure", *wrap(f"The figure, a `mieco.Figure`. Its `table` is what R's function returns, a `Result`. {text}", "    ")]
    out = ["Result", "    " + (f"Of kind {', '.join(f'`{k}`' for k in kind)}." if kind else "What the function gives, as R has it.")]
    if p:
        out[-1] += f" Its tables, for `to_frame()`: {', '.join(f'`{json_text(x)}`' for x in p)}."
    out = [out[0], *wrap(" ".join(out[1].split()), "    ")]
    text = Text(words).paragraphs(page.get("value", []))
    if text:
        text = text.replace(" (see mieco)", "")
        text = re.sub(r"^A mieco result(?: of kind `[^`]*`)?(?: \(see mieco_kinds[^)]*\))?[:,]? *", "", text)
        text = text[:1].upper() + text[1:]
        out += ["", *wrap(text, "    ")]
    return out


def json_text(s):
    return f'"{s}"'


def example(fn):
    """Lines of code that run as they are (python/tests/test_functions.py)."""
    given = calls.call(fn)
    if given is None:
        return ["", *wrap("No example: " + calls.NONE[fn][0].lower() + calls.NONE[fn][1:])]
    lines, made = [], {}

    def value(v):
        if isinstance(v, calls.Made):
            if v.name not in made:
                f, args = calls.made(v.name)
                text = code(f, args)
                made[v.name] = True
                lines.append(f"{v.name} = {text}")
            return v.name
        if isinstance(v, calls.Of):
            return "study"
        if isinstance(v, dict):
            return "{" + ", ".join(f'"{k}": {value(x)}' for k, x in v.items()) + "}"
        if isinstance(v, list):
            return "[" + ", ".join(value(x) for x in v) + "]"
        return f'"{v}"' if isinstance(v, str) else repr(v)

    def code(f, args):
        specs, out, positional = arguments(f), [], True
        whole = args.get("counts") is calls.COUNTS
        for name, v in args.items():
            if whole and v in (calls.DATA, calls.TREE) and f not in ("envfit", "forward_select", "bioenv", "phylo_signal"):
                continue  # The study has them.
            text = value(v)
            first = list(specs)[len(out)] == name if len(out) < len(specs) else False
            positional = positional and first and len(out) < 1
            out.append(text if positional else f"{python_name(name)}={text}")
        return f"mieco.{f}({', '.join(out)})"

    last = code(fn, given)
    study = "study" in " ".join([*lines, last])
    out = [">>> import mieco"] + ([">>> study = mieco.example()"] if study else [])
    for line in [*lines, f"{'figure' if common.draws(fn) else 'r'} = {last}"]:
        out += statement(line)
    if common.draws(fn):
        return out + [">>> text = figure.svg()", ">>> table = figure.table.to_frame()"]
    if fn in ("root_midpoint", "prune_tree", "read_tree"):
        return out + [">>> text = r.to_newick()"]
    return out + [">>> table = r.to_frame()"]


def statement(line, width=96):
    """A line of code as a doctest has it, on several lines when it is long."""
    if len(line) <= width:
        return [f">>> {line}"]
    head, rest = line.split("(", 1)
    out = [f">>> {head}("]
    out += [f"...     {p}" for p in textwrap.wrap(rest[:-1], width - 4, break_long_words=False, break_on_hyphens=False)]
    return out + ["... )"]


def references(fn):
    """The function's own references, as R's help has them."""
    page = pages().get(fn, {})
    text = Text().paragraphs(page.get("references", []))
    return [p for p in text.split("\n\n") if p]


def documentation(fn):
    args = arguments(fn)
    page = pages().get(fn, {})
    lines = [f"{title(fn)}.", ""]
    about = common.description(fn, Text(words))
    lines += [*wrap(about), ""] if about else []
    lines += ["Parameters", "----------"]
    for name, a in args.items():
        if name == "...":
            lines += ["width, height : float, default 7", "    The size of the page, in inches."] if common.draws(fn) else []
            lines.append("**kwargs")
        else:
            lines.append(f"{python_name(name)} : {describe(a)}")
        lines += wrap(parameter(name, a), "    ")
    lines += ["", "Returns", "-------", *returns(fn), ""]
    refs = references(fn)
    if refs:
        lines += ["References", "----------"]
        for n, r in enumerate(refs):
            lines += wrap(r) + ([""] if n < len(refs) - 1 else [])
        lines.append("")
    lines += ["Examples", "--------", *example(fn), ""]
    lines += ["Notes", "-----", *wrap(f"R's help has more, and speaks of R: {R_HELP}{page.get('file', fn)}.html")]
    text = "\n".join(line.rstrip() for line in lines)
    return re.sub(r"\n{3,}", "\n\n", text)


# ---------------------------------------------------------------- source


def source(fn):
    args, out, star = arguments(fn), [], False
    seen_default = dots = False
    for name, a in args.items():
        if name == "...":
            dots = True
            continue
        keyed = common.by_key(name)  # (Left out isn't None.)
        required = a.get("required") and not keyed
        if required and seen_default and not star:
            out.append("*")  # R lets a required argument follow others.
            star = True
        out.append(f"{python_name(name)}: {annotation(a)}" + ("" if required else f" = {'DEFAULT' if keyed else default(a)}"))
        seen_default = seen_default or not required
    if common.draws(fn):
        out += [*([] if star else ["*"]), "width: float = 7", "height: float = 7"]
    if dots:
        out.append("**kwargs: Any")
    text = documentation(fn).replace("\\", "\\\\").replace('"""', '\\"\\"\\"')
    body = "\n".join(("    " + line) if line else "" for line in text.splitlines())
    result = "Figure" if common.draws(fn) else "Result"
    return "@native\ndef {}(\n{}\n) -> {}:\n    \"\"\"{}\n    \"\"\"\n".format(fn, "\n".join(f"    {p}," for p in out), result, body.lstrip())


def files():
    groups = {}
    for fn in functions():
        groups.setdefault(common.group(fn), []).append(fn)
    head = common.headings()
    order = [g for g in head if g in groups]
    out = {}
    for g in order:
        body = "\n\n".join(source(fn) for fn in groups[g])
        names = [t for t in ("Any", "Callable", "Literal", "Mapping", "Sequence", "Union") if re.search(rf"\b{t}\b", re.sub(r'"""[\s\S]*?"""', "", body))]
        own = [t for t in sorted({v for v in TYPES.values() if v.isidentifier() and v[0].isupper()} - {"Result"}) if re.search(rf"\b{t}\b", re.sub(r'"""[\s\S]*?"""', "", body))]
        text = HEAD + "# mypy: disable-error-code=empty-body\n\n" + f'"""{head[g]}."""\n\nfrom __future__ import annotations\n\n'
        text += f"from typing import {', '.join(names)}\n\nfrom .._call import native\n"
        text += "from .._plot import Figure\n" if "-> Figure:" in body else ""
        text += "from .._result import Result\n" if "-> Result:" in body else ""
        text += f"from .._types import {', '.join(['DEFAULT', *own])}\n\n__all__ = [\n" + "".join(f'    "{fn}",\n' for fn in groups[g]) + "]\n\n\n" + body
        out[f"{FOLDER}/{g}.py"] = text
    text = HEAD + '"""The functions that the core runs, by topic."""\n\n'
    for g in sorted(order):
        text += f"from .{g} import (\n" + "".join(f"    {fn},\n" for fn in groups[g]) + ")\n"
    text += "\n#: Topics, as R's reference index has them: what each is called, and its functions.\nTOPICS = {\n"
    for g in order:
        text += f'    "{g}": (\n        {head[g]!r},\n        [\n'.replace("'", '"') + "".join(f'            "{fn}",\n' for fn in groups[g]) + "        ],\n    ),\n"
    text += "}\n\n__all__ = [\n" + "".join(f'    "{fn}",\n' for fn in functions()) + "]\n"
    out[f"{FOLDER}/__init__.py"] = text
    return out


def main():
    check = "--check" in sys.argv[1:]
    stale = common.write_all(files(), FOLDER, check)
    if check and stale:
        raise SystemExit("Not as data-raw/bindings/python_functions.py writes them: " + ", ".join(stale) + ". Run it.")


if __name__ == "__main__":
    main()
