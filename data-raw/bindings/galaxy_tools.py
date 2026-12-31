# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Writes galaxy/: a Galaxy tool for each command of the C program, from the schema.

    python data-raw/bindings/galaxy_tools.py [--check]

One tool a function, but for the metrics of alpha and beta diversity, which
two tools offer as a choice, and for the functions that only run another by
its name (``da_test()``), whose methods are tools. A tool's output is a table,
or, of a function that draws one (``plot_composition()``), a figure. ``--check``
writes nothing, and fails if a file is not what it would write. The files of ``galaxy/test-data/``
are made by example_study.py and test_inputs.py. plans/packaging.md says why it is as it is.
"""

import json
import re
import sys
from xml.sax.saxutils import escape, quoteattr

import calls
import common
from common import Text, arguments, entry, kinds, native, pages, parts, reference_parts, registry_row, schema, title

FOLDER = "galaxy"
PROFILE = "24.0"
REVISION = 0  # @VERSION_SUFFIX@: raise it when a tool changes and mieco's version doesn't

# Commands that have no tool: they run another by its name, whose tools there are. (And
# da_sensitivity(), which runs one again with other settings: a form would need every
# method's own.)
BY_NAME = {"alpha_test", "batch_correct", "count_ord", "da_sensitivity", "da_test", "dist_ord", "dist_test", "feature_assoc", "replace_zeros"}

# Nor have those that say what mieco has, or read a result again: a tool's table and a
# workflow's report have that.
ABOUT = {fn for fn in native() if fn.startswith(("list_", "match_"))} | {"alpha_table", "da_table", "methods_text", "split_level"}

# Arguments that no form can give, or that Galaxy gives.
SKIP = {
    "cpus": None,
    "margin": None,
    "pairs": "Every pair of samples is computed.",
    "warn": None,
    "patterns@ancombc_trend": "The patterns are those that `mieco` tests by default.",
    "assoc_args": "Tests by permutation of the samples need R or Python.",
    "network_args": "The networks are those of the two files.",
    "counts@enterotype": "Distances with a table beside them need the command line.",
}

# What the help of an argument says in place of the schema's text, where that is of what no form can give.
SAYS = {
    "clust@plot_abundance": "How the samples and the features are ordered: by the leaves of a clustering of them, of any of the linkage methods; "
    "pcoa, along the first axis of a principal coordinates analysis; or none, the samples as in the table and the features by rank.",
    "clust@plot_composition": "How the samples are ordered, within each group: pcoa, along the first axis of a principal coordinates analysis of "
    "their Aitchison distances; by the leaves of a clustering, of any of the linkage methods; or none, as in the table.",
    "col@coda_dendrogram": "The colours: one per group, in the order of the groups' levels or by name, as in control=black, else one for everything.",
    "col@plot_composition": "Colours to replace the defaults: one per drawn segment, from the bottom of the bars to the top; or by name, as in Other=black, to "
    "replace only those.",
    "feature_groups@plot_abundance": "Such as their phylum: a colour bar left of the rows.",
    "feature_groups@plot_composition": "Such as their phylum: each group has a hue of its own, and its most abundant features the shades of it.",
    "labels@coda_dendrogram": "How many features to name, from the numerator's end; 0 for none.",
    "limits@coda_dendrogram": "The interval that every balance's axis stands for: two numbers, -u and u.",
    "n_features@plot_abundance": "How many features to draw: those ranked highest. All of them, where there are fewer.",
    "parts@plot_ternary": "Three features, one for each corner of the triangle: bottom left, bottom right, top; or features to be summed into "
    "three parts, each after its part's name, as in Other=Blautia, a line for each feature. A point is then a sample. "
    "Empty: a point is a feature, by its abundance in three groups of samples, which are needed then.",
    "rank@plot_abundance": "How the features are ranked: by the mean, the median or the largest of their relative abundances, or by the share of the "
    "samples that have them (prevalence).",
}

# Options that few change: in a section of their own, closed.
ADVANCED = {
    "seed", "tol", "max_iters", "clust", "conf_level", "strata_method", "n_restarts", "n_burnin", "learning_rate", "momentum", "gradient",
    "theta", "eps", "ridge", "digits", "min_samples", "split_adjust", "n_starts", "bias_adjust", "chunk", "sparse", "epsilon",
}  # fmt: skip
FIGURES = {"ord": "plot_scatter", "coinertia": "plot_scatter", "procrustes_test": "plot_scatter"}


# ---------------------------------------------------------------- text


def words(s):
    """What is in code font, from R's words to those of a form."""
    s = re.sub(r"\bNULL\b", "nothing", s)
    s = re.sub(r"\bTRUE\b", "yes", s)
    s = re.sub(r"\bFALSE\b", "no", s)
    s = re.sub(r"\b(\d+)L\b", r"\1", s)
    s = re.sub(r"^(['\"])(.*)\1$", r"\2", s)
    return s


class Rst(Text):
    bullet = "- "

    def code(self, s):
        s = " ".join(s.split()).replace("`", "'")
        return f"``{s}``" if s else s

    def text(self, s):
        return re.sub(r"(\w)_(?!\w)", r"\1\\_", re.sub(r"([\\`*|])", r"\\\1", s))

    def link(self, kind, value):
        return f"https://doi.org/{value}" if kind == "doi" else value

    def block(self, s):
        return "\n\n::\n\n" + "\n".join("    " + line for line in s.strip("\n").splitlines()) + "\n\n"

    def items(self, content, numbered=False):
        return super().items(content, numbered)


def plain(s):
    """The schema's text for a line of a form."""
    s = re.sub(r",? or any of the objects listed under Input Types|; see Input Types", "", s)
    s = re.sub(r"(^|[.:] )\* `", r"\1`", s)  # the first item of a list
    s = re.sub(r"`([^`]+)`", lambda m: words(m[1]), s)
    return " ".join(s.replace("Default: nothing.", "").split())


def label_of(name, a):
    """A label and a help: the first sentence where it is short enough, or else the name."""
    text = plain(a.get("desc", ""))
    mode = re.match(r"(Samples|Features) mode(?:, with ([^:]*))?: ", text)  # Of plot_ternary(), which has two.
    if mode:
        only = "Only without parts." if mode[1] == "Features" else f"Only with parts{', and ' + mode[2] if mode[2] else ''}."
        text = sentence(text[mode.end() :], only)
    first = re.split(r"(?<=[a-z\)])[.:] ", text, maxsplit=1)
    own = name.replace(".", " ").replace("_", " ")
    own = own[:1].upper() + own[1:]
    if len(first[0]) <= 70 and not a.get("desc", "").startswith("`") and " " in first[0] and not first[0].startswith("Only with"):
        return first[0].rstrip(".:"), first[1] if len(first) > 1 else ""
    return own, text


def condition_text(when):
    """When an argument is used, in words."""

    def one(c):
        if "any" in c:
            return " or ".join(one(x) for x in c["any"])
        p, value = c["param"].replace("_", " "), lambda v: " or ".join("yes" if x is True else "no" if x is False else str(x) for x in v)
        if "is" in c:
            return f"with {p}: {value(c['is'])}"
        if "some" in c:
            return f"with {p}: {value(c['some'])}"
        if "not" in c:
            return f"not with {p}: {value(c['not'])}"
        if "not_null" in c:
            return f"with {p}"
        if "is_null" in c:
            return f"not with {p}"
        return f"with {p} above {c.get('min')}"

    text = ", and ".join(one(c) for c in when) + "."
    return text[:1].upper() + text[1:] if text.startswith("not ") else "Only " + text


# ---------------------------------------------------------------- the form
#
# A form is a list of parts. Each writes its XML, the lines of the command
# (Cheetah), and its value in a test.


def attributes(**given):
    return "".join(f" {k.rstrip('_')}={quoteattr(str(v))}" for k, v in given.items() if v is not None and v != "")


SANITIZE = ('<expand macro="sanitize"/>',)


class Param:
    """One <param>. ``command(ref)`` gives the lines of the command, ``ref`` being its name in Cheetah."""

    def __init__(self, name, type, label, help="", argument=None, body=(), command=None, test=None, **more):
        self.name, self.type, self.label, self.help, self.argument = name, type, label, help, argument
        self.body, self.command, self.test_value, self.more = list(body), command, test, more
        self.key = argument or name  # of its value in a call of calls.py

    def xml(self, pad):
        implied = self.argument and slug(self.argument.replace("-", "_")) == self.name and "." not in self.argument
        head = f"{pad}<param" + attributes(
            name=None if implied else self.name, argument=self.argument and f"--{self.argument}", type=self.type, **self.more, label=self.label, help=self.help
        )
        if not self.body:
            return [head + "/>"]
        return [head + ">", *(pad + "    " + line for line in self.body), pad + "</param>"]

    def lines(self, prefix):
        return self.command(prefix + self.name) if self.command else []

    def test(self, given, pad):
        """Its value in a test; takes what it uses out of ``given``."""
        if self.key not in given:
            return []
        value = given.pop(self.key)
        value = self.test_value(value) if self.test_value else value
        if value is None:
            return []
        extra = ""
        if self.type == "data":
            ext = {"moxi": "binary", "biom": "biom1", "nwk": "newick", "tsv": "tabular"}[value.rsplit(".", 1)[1]]
            extra = f' ftype="{ext}"'
        return [f"{pad}<param name={quoteattr(self.name)} value={quoteattr(str(value))}{extra}/>".replace("\n", "&#10;")]

    def used(self, given):
        return self.key in given


class Group:
    """<section>: parts that are shown together."""

    def __init__(self, name, label, items, expanded=False):
        self.name, self.label, self.items, self.expanded = name, label, items, expanded

    def xml(self, pad):
        out = [f'{pad}<section name="{self.name}" title={quoteattr(self.label)} expanded="{str(self.expanded).lower()}">']
        for x in self.items:
            out += x.xml(pad + "    ")
        return [*out, f"{pad}</section>"]

    def lines(self, prefix):
        return [line for x in self.items for line in x.lines(f"{prefix}{self.name}.")]

    def test(self, given, pad):
        inner = [line for x in self.items for line in x.test(given, pad + "    ")]
        return [f'{pad}<section name="{self.name}">', *inner, f"{pad}</section>"] if inner else []

    def used(self, given):
        return any(x.used(given) for x in self.items)


class Conditional:
    """<conditional>: a choice, and the parts that each of its values shows."""

    def __init__(self, name, chooser, whens, pick=None):
        self.name, self.chooser, self.whens, self.pick = name, chooser, whens, pick

    def xml(self, pad):
        out = [f'{pad}<conditional name="{self.name}">', *self.chooser.xml(pad + "    ")]
        for value, items in self.whens.items():
            if not items:
                out.append(f'{pad}    <when value="{value}"/>')
                continue
            out.append(f'{pad}    <when value="{value}">')
            for x in items:
                out += x.xml(pad + "        ")
            out.append(f"{pad}    </when>")
        return [*out, f"{pad}</conditional>"]

    def lines(self, prefix):
        own = f"{prefix}{self.name}."
        out = self.chooser.lines(own)
        # The same lines for several values are written once.
        groups = {}
        for value, items in self.whens.items():
            lines = [line for x in items for line in x.lines(own)]
            if lines:
                groups.setdefault(tuple(lines), []).append(value)
        first = True
        for lines, values in groups.items():
            test = f"== '{values[0]}'" if len(values) == 1 else f"in {values!r}"
            out.append(f"{'#if' if first else '#elif'} str(${own}{self.chooser.name}) {test}")
            out += ["    " + line for line in lines]
            first = False
        return out + (["#end if"] if groups else [])

    def test(self, given, pad):
        if not self.used(given):
            return []
        value = self.pick(given) if self.pick else str(given.get(self.chooser.argument, default_of(self.chooser))).lower()
        given = given  # the parts take theirs out
        inner = [f'{pad}    <param name="{self.chooser.name}" value={quoteattr(value)}/>']
        given.pop(self.chooser.argument, None)
        for x in self.whens[value]:
            inner += x.test(given, pad + "    ")
        return [f'{pad}<conditional name="{self.name}">', *inner, f"{pad}</conditional>"]

    def used(self, given):
        return self.chooser.used(given) or any(x.used(given) for items in self.whens.values() for x in items)


def default_of(param):
    return param.more.get("default_")


class Tables:
    """<repeat>: several tables of counts, by name."""

    def __init__(self, name, label, help):
        self.name, self.label, self.help = name, label, help

    def xml(self, pad):
        return [
            f'{pad}<repeat name="{self.name}" title="Table" min="2" help={quoteattr(self.help)}>',
            f'{pad}    <param name="name" type="text" optional="false" label="Name of the table" help="Letters, digits and _.">',
            f'{pad}        <validator type="regex" message="Letters, digits and _, beginning with a letter">^[A-Za-z][A-Za-z0-9_]*$</validator>',
            f"{pad}    </param>",
            f'{pad}    <param name="table" type="data" format="tabular,biom1,binary" label="Table of counts"/>',
            f"{pad}</repeat>",
        ]

    def lines(self, prefix):
        return [f"--{self.name}", f"#for $one in ${prefix}{self.name}", "    '$one.name=$one.table'", "#end for"]

    def test(self, given, pad):
        out = []
        for name, file in given.pop(self.name, {}).items():
            file = file_of(file)
            out += [
                f'{pad}<repeat name="{self.name}">',
                f'{pad}    <param name="name" value="{name}"/>',
                f'{pad}    <param name="table" value="{file}" ftype="{"binary" if file.endswith("moxi") else "tabular"}"/>',
                f"{pad}</repeat>",
            ]
        return out

    def used(self, given):
        return self.name in given


# ---------------------------------------------------------------- an argument as a part of the form

FORMATS = {
    "counts": "tabular,biom1,binary",
    "metadata": "tabular",
    "dist": "tabular,binary",
    "tree": "newick,binary",
    "result": "binary",
    "ordination": "tabular,binary",
    "alpha": "tabular,binary",
    "table": "tabular",
    "matrix": "tabular",
}


def file_of(v):
    """The file of galaxy/test-data/ that a value of calls.py is."""
    if isinstance(v, calls.Made):
        return f"{v.name}.moxi"
    return {"counts": "counts.tsv", "data": "metadata.tsv", "tree": "tree.nwk"}[v.name]


def given_if(test, *lines):
    return [f"#if {test}", *("    " + line for line in lines), "#end if"]


def optional(a):
    return not a.get("required")


def file_param(name, a, flag=None):
    label, help = label_of(name, a)
    types = [t for t in [a["type"], *a.get("forms", [])] if t in FORMATS]
    formats = ",".join(dict.fromkeys(f for t in types for f in FORMATS[t].split(",")))
    label = {"counts": "Table of counts", "dm": "Distances between the samples", "tree": "Tree"}.get(name, label)
    if name == "counts":
        help = "Tab-separated text, a BIOM table (JSON or text, not HDF5) or a moxi file. " + ("" if a.get("required") else help)
    if name == "tree":
        help = "Newick, or a moxi file that has a tree. Not needed when the table of counts is a moxi file with its tree."
    if name == "dm":
        help = "A result file (moxi) of another mieco tool, or a table: square, or a row per pair of samples."
    value = f"'${{ref}}'" if not flag else f"'{flag}${{ref}}'"

    def command(ref):
        line = f"--{name} " + value.replace("${ref}", f"${ref}")
        return given_if(f"${ref}", line) if optional(a) else [line]

    return Param(
        slug(name), "data", label, sentence(help), name, command=command, test=file_of, format=formats, optional="true" if optional(a) else None
    )


def slug(name):
    return name.replace(".", "_")


def sentence(*parts_):
    text = " ".join(p.strip()[:1].upper() + p.strip()[1:] for p in parts_ if p and p.strip())
    return re.sub(r"([a-z0-9\)])$", r"\1.", text)


def number_text(v):
    if v == "Inf":
        return None
    if isinstance(v, float):
        v = float(f"{v:.15g}")
        return repr(int(v)) if v == int(v) and abs(v) < 1e15 else repr(v)
    return str(v)


def numbers_param(name, a, label, help):
    """Several numbers: text. (Or the words that can stand for them: `sqrt` of random_forest(max_features = ).)"""
    v = a.get("default")
    v = v if isinstance(v, list) else [] if v is None or v == "auto" else [v]
    default = " ".join(number_text(x) for x in v)
    choices = [str(c) for c in a.get("choices", []) if c is not None]
    what, pattern = "Numbers, separated by spaces", "[-+0-9.eE ]*"
    if choices:
        what = "Numbers or these words, or some of both, separated by spaces"
        pattern = f" *(([-+0-9.eE]+|{'|'.join(map(re.escape, choices))})( +|$))*"
    body = [f'<validator type="regex" message={quoteattr(what)}>^{escape(pattern)}$</validator>']
    if len(v) > 6:
        default, help = "", sentence(help, f"Empty: {number_text(v[0])}, {number_text(v[1])}, ..., {number_text(v[-1])}.")

    def command(ref):
        return given_if(f"str(${ref}).strip() != '{default}'", f"--{name} ${ref}")

    return Param(
        slug(name), "text", label, sentence(help, what), name, body, command, lambda v: " ".join(map(str, v if isinstance(v, list) else [v])), value=default, optional="true",
    )  # fmt: skip


def lines_param(name, a, label, help, what="One per line."):
    """Several words: a text of several lines, as names can hold any other separator."""

    def command(ref):
        loop = [f"--{name}", f"#for $word in [w.strip() for w in str(${ref}).replace('__cn__', '\\n').splitlines() if w.strip()]", "    '$word'", "#end for"]
        return loop if a.get("required") else given_if(f"str(${ref}).strip()", *loop)

    def test(v):
        if isinstance(v, dict):
            return "\n".join(f"{k}={x}" for k, x in v.items())
        return "\n".join(map(str, v)) if isinstance(v, list) else str(v)

    return Param(slug(name), "text", label, sentence(help, what), name, SANITIZE, command, test, area="true", optional="false" if a.get("required") else "true")


def text_param(name, a, label, help):
    return Param(
        slug(name), "text", label, sentence(help), name, SANITIZE,
        lambda ref: [f"--{name} '${ref}'"] if a.get("required") else given_if(f"str(${ref}).strip()", f"--{name} '${ref}'"),
        optional="false" if a.get("required") else "true",
    )  # fmt: skip


def number_param(name, a, label, help):
    kind = "integer" if a["type"] == "integer" else "float"
    default = a.get("default")
    auto = default == "auto" or (a.get("auto") and default is None)
    every = default is True  # (`labels` of coda_dendrogram(): all of them, or a number.)
    empty = default is None or auto or every or default == "Inf"
    if empty and optional(a):
        said = plain(a["auto"]) if auto and a.get("auto") else "all." if every else plain(a.get("null", ""))
        help = sentence(help, f"Empty: {'chosen from the data. ' + said if auto else said or 'as the function has it'}")
    lo, hi = a.get("min"), a.get("max")
    if isinstance(lo, int) and lo <= -(2**31) + 1:  # any integer
        lo = hi = None
    body, more = [], {}
    if (a.get("exclusive_min") and lo is not None) or (a.get("exclusive_max") and hi not in (None, "Inf")):
        limits = {}
        if lo is not None:
            limits |= {"min": number_text(lo)} | ({"exclude_min": "true"} if a.get("exclusive_min") else {})
        if hi not in (None, "Inf"):
            limits |= {"max": number_text(hi)} | ({"exclude_max": "true"} if a.get("exclusive_max") else {})
        body = [f'<validator type="in_range"{attributes(**limits)}/>']
    if lo is not None:
        more["min"] = number_text(lo)
    if hi not in (None, "Inf"):
        more["max"] = number_text(hi)
    value = None if empty else number_text(default)

    def command(ref):
        if value is None:
            return [f"--{name} ${ref}"] if a.get("required") else given_if(f"str(${ref}) != ''", f"--{name} ${ref}")
        return given_if(f"float(str(${ref})) != {value}", f"--{name} ${ref}")

    return Param(slug(name), kind, label, sentence(help), name, body, command, None, value=value, optional="true" if value is None and optional(a) else None, **more)


def select_param(name, a, label, help, multiple=False):
    rows = schema()["registries"].get(a.get("from"), {})
    default, choices = a.get("default"), a["choices"]
    # One of the choices, or FALSE for none of them: a legend.
    if default is not None and "logical" in a.get("forms", []) and "none" not in choices:
        default, choices = "false" if default is False else default, [*choices, "false"]
    chosen = default if isinstance(default, list) else [default]
    body = []
    for c in choices:
        if c is None:
            continue
        said = rows.get(c, {}).get("name") if isinstance(c, str) else None
        text = said if said and a.get("from") != "norms" else f"{c}: {said}" if said and said.lower() != str(c) else "none" if c == "false" and c not in a["choices"] else str(c)
        body.append(f"<option value={quoteattr(str(c))}{' selected=' + chr(34) + 'true' + chr(34) if c in chosen else ''}>{escape(text)}</option>")
    none = optional(a) and (default is None or default == "auto" and "auto" not in a["choices"])
    if none:
        help = sentence(help, f"None: {plain(a['null'])}" if a.get("null") and plain(a["null"]) not in help else "")
    if default == "auto" and none and a.get("auto"):
        help = sentence(help, plain(a["auto"]))

    def command(ref):
        if multiple:
            same = ",".join(map(str, chosen))
            return given_if(f"${ref} and str(${ref}) != '{same}'", f"--{name}", f"#for $one in str(${ref}).split(',')", "    '$one'", "#end for")
        if a.get("required"):
            return [f"--{name} '${ref}'"]
        if none:
            return given_if(f"${ref}", f"--{name} '${ref}'")
        return given_if(f"str(${ref}) != '{default}'", f"--{name} '${ref}'")

    p = Param(
        slug(name), "select", label, sentence(help), name, body, command, lambda v: ",".join(map(str, v)) if isinstance(v, list) else v,
        optional="true" if none else None, multiple="true" if multiple else None,
    )  # fmt: skip
    p.more["default_"] = None
    p.default = default
    return p


def logical_param(name, a, label, help):
    default = a.get("default")
    if default is None and optional(a):  # three states
        b = {**a, "choices": ["true", "false"]}
        return select_param(name, b, label, help)
    on = str(bool(default)).lower()
    p = Param(
        slug(name), "boolean", label, sentence(help), name,
        command=lambda ref: given_if(f"str(${ref}) != '{on}'", f"--{name} ${ref}"),
        test=lambda v: str(v).lower(), truevalue="true", falsevalue="false", checked=on,
    )  # fmt: skip
    return p


def option(name, a):
    """The part of an argument that is no column of the metadata."""
    label, help = label_of(name, a)
    if a.get("when"):
        help = sentence(help, condition_text(a["when"]))
    type, forms, many = a["type"], a.get("forms", []), a.get("max_n") != 1
    if type in ("counts", "dist", "tree", "result", "ordination", "alpha", "table") or (type == "object" and "string" not in forms):
        return file_param(name, a)
    if type == "object":  # taxonomy of lefse(): a table, by its file
        return file_param(name, {**a, "forms": ["table"]})
    if type == "choice" and a.get("choices"):
        return select_param(name, a, label, help, many)
    if type == "logical":
        return logical_param(name, a, label, help)
    if type in ("integer", "number"):
        if "list" in forms:
            return lines_param(name, a, label, help, "One number; or several, one per line, with a name where it has one, as name=5.")
        if many:
            return numbers_param(name, a, label, help)
        if a.get("choices"):  # rmt of assoc_network(threshold = )
            help = sentence(help, f"Or one of: {', '.join(map(str, a['choices']))}.")
            return text_param(name, a, label, help)
        return number_param(name, a, label, help)
    if type in ("features", "levels") or (type == "string" and many):
        return lines_param(name, a, label, help)
    if type == "rank":
        return rank_part(name, optional(a), plain(a["desc"]))
    if type == "string":
        return text_param(name, a, label, help)
    if type == "list":
        return lines_param(name, a, label, help, "One per line, as name=value.")
    if type == "column_sets":
        return lines_param(name, a, label, help, "One set per line, by name: a formula, as in chemistry=~ ph + salt, or a column.")
    if type in ("samples", "columns"):  # of a function that takes no metadata
        p = file_param(name, {**a, "type": "table", "forms": []}, "@")
        p.help = sentence(help, "A table with a row per sample: the names of the samples, and one column of values.")
        return p
    raise SystemExit(f"galaxy_tools.py: no part of a form for `{name}`, of type {type}.")


def rank_part(name, none=False, help=""):
    """A rank of the taxonomy: of a table's, or of the one that the file of counts has. Or ``none``."""
    of_table = '<option value="table">A column of a table with a row per feature</option>'
    chooser = Param(
        "source", "select", "Groups of the features", help if none else "Such as the ranks of their taxonomy.",
        body=[
            '<option value="none" selected="true">None</option>' if none else of_table.replace(">", ' selected="true">', 1), *([of_table] if none else []),
            '<option value="study">A rank of the taxonomy in the moxi or BIOM file of counts</option>',
        ],
    )  # fmt: skip
    whens = {
        "table": [
            Param("taxonomy", "data", "Table of the features", "Its first column has their names.", format="tabular"),
            Param(
                "rank", "data_column", "Column of groups", argument=name, data_ref="taxonomy", use_header_names="true",
                command=lambda ref: [f"--{name} \"@${ref[:-4]}taxonomy::\\$(column '${ref[:-4]}taxonomy' ${ref})\""],
                test=lambda v: common.read("galaxy/test-data/taxonomy.tsv").splitlines()[0].split("\t").index(v) + 1,
            ),
        ],
        "study": [Param("rank", "text", "Rank", "Such as Phylum.", name, SANITIZE, lambda ref: [f"--{name} '${ref}'"], optional="false")],
    }  # fmt: skip
    part = Conditional("groups_of", chooser, ({"none": []} if none else {}) | whens, pick=lambda given: "table")
    whens["table"][0].test = lambda given, pad: [f'{pad}<param name="taxonomy" value="taxonomy.tsv" ftype="tabular"/>']
    return part


# ---------------------------------------------------------------- the metadata

FROM_METADATA = ("samples", "columns", "model", "formula")


def metadata_columns(given):
    head = common.read("galaxy/test-data/metadata.tsv").splitlines()[0].split("\t")
    return lambda v: ",".join(str(head.index(x) + 1) for x in (v if isinstance(v, list) else [v]))


def from_metadata(name, a, table):
    """An argument that names columns: chosen from the table's, or written where the metadata is in a study's file."""
    label, help = label_of(name, a)
    if a.get("when"):
        help = sentence(help, condition_text(a["when"]))
    required = a.get("required") and not other_forms(a)
    if a["type"] in ("model", "formula"):
        help = sentence(help, "Columns by their names, as in ~ diet * day; names with spaces between backticks.")
        return Param(
            slug(name), "text", label, help, name, SANITIZE,
            lambda ref: [f"--{name} '${ref}'"] if required else given_if(f"str(${ref}).strip()", f"--{name} '${ref}'"),
            optional="false" if required else "true",
        )  # fmt: skip
    many = a["type"] == "columns"
    if not table:
        b = {**a, "required": required}
        return lines_param(name, b, label, help, "Names of columns, one per line.") if many else text_param(name, b, label, sentence(help, "The name of a column."))

    def command(ref):
        if many:
            loop = [f"--{name}", f"#for $one in str(${ref}).split(',')", f"    \"\\$(column '$samples_data.data' $one)\"", "#end for"]
            return loop if required else given_if(f"${ref}", *loop)
        line = f"--{name} \"\\$(column '$samples_data.data' ${ref})\""
        return [line] if required else given_if(f"${ref}", line)

    return Param(
        slug(name), "data_column", label, sentence(help), name, command=command, test=metadata_columns(None), data_ref="data",
        use_header_names="true", multiple="true" if many else None, optional=None if required else "true",
    )  # fmt: skip


def with_places(specs):
    """The arguments, those that say where the samples are (``space``) as columns of the metadata, or a table or distances."""
    return {
        name: {**a, "type": "columns", "forms": ["table" if f == "matrix" else f for f in a["forms"]]} if a["type"] == "object" and "columns" in a.get("forms", []) else a
        for name, a in specs.items()
    }


def other_forms(a):
    """Whether the argument can be a file in place of columns (the second table of cross_assoc())."""
    forms = a.get("forms", [])
    if a["type"] == "samples":  # what first_differences() differences
        return bool(a.get("required")) and "values" in forms
    return a["type"] == "columns" and any(f in ("table", "dist", "counts") for f in forms)


def one_of(specs, names):
    """Whether a rule asks for one of these (or of others that are given in no other way)."""
    rules = next((entry(fn).get("rules", []) for fn in native() if arguments(fn).get("data") is specs["data"] and set(names) <= set(arguments(fn))), [])
    return any(set(asked) <= set(names) for rule in rules if not rule.get("when") for asked in [[x for x in rule.get("one_of", []) if isinstance(x, str)]] if asked)


def metadata_part(specs, names):
    """Where the metadata is, and all that is said of its columns."""
    needed = specs["data"].get("required") or one_of(specs, names) or any(specs[n].get("required") and not other_forms(specs[n]) for n in names)
    chooser = Param(
        "source", "select", "Metadata of the samples",
        "A table with a row per sample, whose first column has the samples' names; or the file of the study itself.",
        body=[
            *([] if needed else ['<option value="none" selected="true">None</option>']),
            f'<option value="table"{" selected=" + chr(34) + "true" + chr(34) if needed else ""}>A table of text</option>',
            '<option value="study">A moxi or BIOM file that has it, such as that of the counts</option>',
        ],
    )  # fmt: skip
    data = lambda table: Param(  # noqa: E731
        "data", "data", "Table of metadata" if table else "File that has the metadata", argument="data",
        help="" if table else "The columns are named by hand.", format="tabular" if table else "biom1,binary",
        command=lambda ref: [f"--data '${ref}'"], test=file_of,
    )  # fmt: skip
    whens = {} if needed else {"none": []}
    for source in ("table", "study"):
        whens[source] = [data(source == "table"), *(from_metadata(n, specs[n], source == "table") for n in names)]
    return Conditional("samples_data", chooser, whens, pick=lambda given: "table")


# ---------------------------------------------------------------- a tool


def controls(specs):
    """The arguments that decide whether others are used, as conditionals can say: {control: {argument: values}}."""
    out = {}
    for name, a in specs.items():
        when = a.get("when") or []
        if len(when) != 1 or "param" not in when[0] or not ({"is", "not"} & when[0].keys()):
            continue
        c = specs.get(when[0]["param"])
        if c is None or c["type"] not in ("choice", "logical") or c.get("when") or a["type"] in FROM_METADATA or a["type"] == "metadata":
            continue
        if (c["type"] == "choice" and c.get("max_n") != 1) or (c.get("default") is None and optional(c)):
            continue
        ids = [x for x in c["choices"] if x is not None] if c["type"] == "choice" else [True, False]
        values = [v for v in ids if (v in when[0]["is"] if "is" in when[0] else v not in when[0]["not"])]
        out.setdefault(when[0]["param"], {})[name] = values
    return out


def phylogenetic(id, metrics):
    row = schema()["registries"][metrics][id]
    return bool(row.get("tree") or row.get("phylo"))


def form(fn):
    """The parts of the form of a function, and what it leaves out: {argument: why}."""
    specs, left_out = dict(arguments(fn)), {}
    for key, why in SKIP.items():
        name, _, only = key.partition("@")
        if name in specs and (not only or only == fn):
            del specs[name]
            if why:
                left_out[name] = why
    specs.pop("...", None)
    if common.draws(fn):  # What a split adds to its figure: which levels, and how many.
        split = entry(fn).get("split") or {}
        for name, a in common.look_up(split.get("args", [])).items():
            specs[name] = {**a, "desc": a["desc"][:1].upper() + a["desc"][1:], "when": [{"param": "split", "not_null": True}]}
        if "shared_axes" in specs:
            specs["shared_axes"]["default"] = split["shared_axes"][0]
        left_out["sub, caption, xlab, ylab, cex"] = "The other titles, and the size of the text."
    specs = with_places(specs)
    specs = {name: {**a, "desc": SAYS[f"{name}@{fn}"]} if f"{name}@{fn}" in SAYS else a for name, a in specs.items()}
    # An argument that no value of another's allows.
    for name, a in list(specs.items()):
        if any(c.get("is") == [] for c in a.get("when") or []):
            del specs[name]

    out, used = [], set()
    # Files first.
    for name, a in specs.items():
        if a["type"] == "list" and name == "counts":
            out.append(Tables(name, "Tables", "Two or more tables of the same samples."))
        elif a["type"] in FORMATS and a["type"] != "metadata" and a.get("required"):
            out.append(option(name, a))
        elif a["type"] == "object" and a.get("required"):
            out.append(file_param(name, a))
        else:
            continue
        used.add(name)
    for name, a in specs.items():
        if other_forms(a) and a.get("required"):
            label, help = label_of(name, a)
            b = {**a, "required": False, "type": "table", "forms": [f for f in a["forms"] if f in FORMATS]}
            b["forms"] += ["alpha"] if "values" in a["forms"] else []
            p = file_param(name, b, "@")
            p.name, p.label = f"{name}_file", f"{label}: a file"
            p.help = "Or columns of the metadata, below."
            p.key = f"{name}_file"
            out.append(p)
    if any(a["type"] == "counts" or "counts" in (a.get("forms") or []) or (a["type"] == "list" and n == "counts") for n, a in specs.items()):
        out.append(
            Param(
                "samples", "select", "Samples are in the table's", "Of a table of text. A BIOM table and a moxi file say it themselves.",
                body=['<option value="columns" selected="true">columns, features in rows</option>', '<option value="rows">rows, features in columns</option>'],
                command=lambda ref: given_if(f"str(${ref}) == 'rows'", "--samples rows"),
            )
        )  # fmt: skip

    # The metadata, and the columns.
    if "data" in specs:
        names = [n for n, a in specs.items() if a["type"] in FROM_METADATA]
        out.append(metadata_part(specs, names))
        used |= {"data", *names}

    # The options; those that hang on another are shown with it.
    held = controls(specs)
    metrics = specs.get("metric", {}).get("from")
    if metrics and "tree" in specs and specs["metric"].get("max_n") == 1:
        held.setdefault("metric", {})
        for name in ("tree", "taxa_dm"):
            if name in specs:
                ids = [c for c in specs["metric"]["choices"] if phylogenetic(c, metrics)]
                pairwise = [c for c in ids if re.search("mpd|mntd", c)]
                held["metric"][name] = pairwise if name == "taxa_dm" else ids
                specs[name] = {k: v for k, v in specs[name].items() if k != "when"}
    if metrics and specs["metric"].get("max_n") == 1:
        # Of a metric are the arguments that its own function has.
        own = {c: arguments(schema()["registries"][metrics][c]["fn"]) for c in specs["metric"]["choices"]}
        for name in held.get("metric", {}):
            if name not in ("tree", "taxa_dm"):
                held["metric"][name] = [c for c in own if name in own[c]]
    hidden = {n for of in held.values() for n in of}
    main, advanced = [], []
    for name, a in specs.items():
        if name in used or name in hidden:
            continue
        p = option(name, {k: v for k, v in a.items()} if name not in held else a)
        if name in held:
            ids = [str(c) for c in a["choices"] if c is not None] if a["type"] == "choice" else ["true", "false"]
            if a["type"] == "logical":  # a choice of a conditional is a select
                b = {**a, "type": "choice", "choices": ["true", "false"], "default": str(a["default"]).lower()}
                p = select_param(name, b, p.label, p.help)
            whens = {c: [] for c in ids}
            for other, values in held[name].items():
                b = {k: v for k, v in specs[other].items() if k != "when"}
                for v in values:
                    whens[str(v).lower() if isinstance(v, bool) else str(v)].append(option(other, b))
            default = str(p.default)
            part = Conditional(f"{slug(name)}_options", p, whens, pick=lambda g, n=name, d=default: str(g.get(n, d)).lower() if d in ("true", "false") else str(g.get(n, d)))
        else:
            part = p
        (advanced if name in ADVANCED and not (name == "clust" and common.draws(fn)) else main).append(part)  # (The order of what is drawn.)
    out += main
    if advanced:
        out.append(Group("advanced", "More options", advanced))
    return out, left_out


FIGURE_FORMATS = ['<option value="svg" selected="true">SVG</option>', '<option value="pdf">PDF</option>', '<option value="png">PNG</option>']


# What a figure of an ordination takes, of all that its plot does.
def figure_part(fn):
    whens = {
        "no": [],
        "yes": [
            Param(
                "groups", "text", "Color by", "The name of a column of the metadata. Empty: one color.", body=SANITIZE, optional="true",
                command=lambda ref: given_if(f"str(${ref}).strip()", f"--plot.groups '${ref}'"),
            ),
            Param(
                "ellipses", "select", "Ellipses of the groups", optional="true",
                body=["<option value=\"conf\">Confidence of the group's center</option>", '<option value="data">Spread of the samples</option>'],
                command=lambda ref: given_if(f"${ref}", f"--plot.ellipses '${ref}'"),
            ),
            Param(
                "format", "select", "Format of the figure", "SVG and PDF can be enlarged and edited; PNG is a picture of 150 pixels to the inch.",
                body=FIGURE_FORMATS, command=lambda ref: [f"--plot.format '${ref}'"],
            ),
        ],
    }  # fmt: skip
    chooser = Param("draw", "select", "Draw a figure", None, body=['<option value="no" selected="true">No</option>', '<option value="yes">Yes</option>'])
    part = Conditional("figure", chooser, whens, pick=lambda given: "yes")
    part.used = lambda given: False
    return part


# The figure of a function that draws a table: always there, so what is asked is its format, size and title.
def drawing_part():
    def number(name, type, label, help, default, least):
        return Param(
            name, type, label, help, value=default, min=least,
            command=lambda ref: given_if(f"float(str(${ref})) != {default}", f"--plot.{name} ${ref}"),
        )  # fmt: skip

    format = Param(
        "format", "select", "Format of the figure", "SVG and PDF can be enlarged and edited; PNG is a picture.",
        body=FIGURE_FORMATS, command=lambda ref: [f"--plot.format '${ref}'"],
    )  # fmt: skip
    dpi = number("dpi", "integer", "Pixels to the inch", "150 is for a screen; 300 or 600 for print.", "150", "1")
    title = Param(
        "main", "text", "Title of the figure", "Empty: the figure's own.", body=SANITIZE, optional="true",
        command=lambda ref: given_if(f"str(${ref}).strip()", f"--main '${ref}'"),
    )  # fmt: skip
    size = [number(name, "float", f"{name.capitalize()} of the figure, in inches", "", "7", "0.1") for name in ("width", "height")]
    part = Group("figure", "Figure", [Conditional("file", format, {"svg": [], "pdf": [], "png": [dpi]}), *size, title], expanded=True)
    part.used = lambda given: False  # (The tests of MORE_TESTS and drawing_tests() write theirs.)
    return part


def is_tree(fn):
    return fn in ("prune_tree", "root_midpoint")


def draws(fn):
    return any(k in FIGURES for k in kinds(fn)) and "split" not in kinds(fn)


def figure_output(input, label, filter=None):
    """The figure's <data>, whose format is that of the parameter ``input``."""
    return [
        f'<data name="figure_file" format="svg" label="${{tool.name}} on ${{on_string}}{label}">',
        *([f"    <filter>{filter}</filter>"] if filter else []),
        "    <change_format>",
        *(f'        <when input="{input}" value="{f}" format="{f}"/>' for f in ("pdf", "png")),
        "    </change_format>",
        "</data>",
    ]


def outputs(fn):
    """(the choice of outputs, <outputs>, lines of the command)."""
    others = [p for p in parts(fn)[1:]] + (["matrix"] if "dist" in kinds(fn) else [])
    options = ['<option value="result">The whole result, as a moxi file: for other mieco tools, R or Python</option>']
    texts = {"levels": "levels: a row for each level of the split", "matrix": "matrix: the distances as a square table", "pairwise": "pairwise: tests of pairs of groups"}
    options += [f'<option value="{p}">{escape(texts.get(p, p))}</option>' for p in others if p != "matrix" or "dist" in kinds(fn)]
    always = "The figure and the table of what it draws are always written." if common.draws(fn) else "The result's table is always written."
    choice = Param("outputs", "select", "Also write", always, body=options, multiple="true", optional="true")
    if is_tree(fn):
        xml = [f'<data name="output" format="newick" label="${{tool.name}} on ${{on_string}}"/>']
        return None, xml, ["--out '$output'"]
    if common.draws(fn):  # The figure first.
        xml = [*figure_output("figure.file.format", ""), '<data name="output" format="tabular" label="${tool.name} on ${on_string}: table"/>']
        lines = ["--plot '$figure_file'", "--out '$output'"]
    else:
        xml = ['<data name="output" format="tabular" label="${tool.name} on ${on_string}"/>']
        lines = ["--out '$output'"]
    xml += [
        '<data name="result_moxi" format="binary" label="${tool.name} on ${on_string}: result (moxi)">',
        "    <filter>outputs and 'result' in outputs</filter>",
        "</data>",
    ]
    lines += given_if("$outputs and 'result' in str($outputs).split(',')", "--result '$result_moxi'")
    for p in others:
        xml += [
            f'<data name="part_{p}" format="tabular" label="${{tool.name}} on ${{on_string}}: {p}">',
            f"    <filter>outputs and '{p}' in outputs</filter>",
            "</data>",
        ]
        lines += given_if(f"$outputs and '{p}' in str($outputs).split(',')", f"--part {p} '$part_{p}'")
    if draws(fn):
        xml += figure_output("figure.format", ": figure", "figure['draw'] == 'yes'")
        lines += given_if("str($figure.draw) == 'yes'", "--plot '$figure_file'")
    return choice, xml, lines


def command_has(flags):
    return ["            <assert_command>", *(f'                <has_text text="--{n} "/>' for n in flags), "            </assert_command>"]


def drawing_tests(body, flags):
    """A test for each format of the figure, all of the same call: with the whole result, with a title, and with a size."""
    figure = {
        "svg": ([], ['<has_text text="&lt;svg"/>', '<has_text text="Blautia"/>']),
        "pdf": (['<param name="main" value="Gut &amp; diet"/>'], ['<has_text text="%PDF-1.4"/>']),
        "png": (['<param name="width" value="5"/>', '<param name="height" value="4"/>'], ['<has_image_width width="360"/>', '<has_image_height height="288"/>']),
    }  # fmt: skip
    out = []
    for f, (more, checks) in figure.items():
        whole = f == "svg"
        out += [
            f'        <test expect_num_outputs="{3 if whole else 2}">',
            *body,
            '            <section name="figure">',
            '                <conditional name="file">',
            f'                    <param name="format" value="{f}"/>',
            *(['                    <param name="dpi" value="72"/>'] if f == "png" else []),
            "                </conditional>",
            *("                " + line for line in more),
            "            </section>",
            *(['            <param name="outputs" value="result"/>'] if whole else []),
            f'            <output name="figure_file" ftype="{f}">',
            "                <assert_contents>",
            *("                    " + line for line in checks),
            "                </assert_contents>",
            "            </output>",
        ]
        if whole:
            out += [*TABLE_AND_RESULT, *command_has([*flags, "plot"])]
        elif f == "pdf":
            out += command_has(["main"])
        else:
            out += command_has(["plot.dpi", "plot.width", "plot.height"])
        out.append("        </test>")
    return out


TABLE_AND_RESULT = [
    '            <output name="output" ftype="tabular">',
    "                <assert_contents>",
    '                    <has_n_lines min="2"/>',
    '                    <has_n_columns min="2"/>',
    "                </assert_contents>",
    "            </output>",
    '            <output name="result_moxi" ftype="binary">',
    "                <assert_contents>",
    '                    <has_size min="200"/>',
    "                </assert_contents>",
    "            </output>",
]


def tests(fn, items, choice):
    given = calls.call(fn)
    if given is None:
        return [], 0
    given = dict(given)
    flags = [n for n in given if not isinstance(given[n], dict) and same_as_default(fn, n, given[n]) is False]
    for name in list(given):
        if name in arguments(fn) and other_forms(arguments(fn)[name]) and isinstance(given[name], calls.Of):
            given[f"{name}_file"] = given.pop(name)
    body = [line for x in items for line in x.test(given, "            ")]
    if given:
        raise SystemExit(f"galaxy_tools.py: the test of {fn} can't give {', '.join(given)}.")
    if common.draws(fn):
        return drawing_tests(body, flags), 1
    out = [f'        <test expect_num_outputs="{1 if is_tree(fn) else 2}">', *body]
    if is_tree(fn):
        out += ['            <output name="output" ftype="newick">', "                <assert_contents>", '                    <has_text text="Bacteroides"/>', "                </assert_contents>", "            </output>"]  # fmt: skip
    else:
        out += ['            <param name="outputs" value="result"/>', *TABLE_AND_RESULT]
    out += command_has(flags)
    return [*out, "        </test>"], 1


def same_as_default(fn, name, value):
    return arguments(fn).get(name, {}).get("default", "?") == value


# Of ordinations: a figure too, and a study's file in place of tables of text. Of those that draw a table: what
# their other forms take (a rank of the study's own, a tree, groups in place of parts).
MORE_TESTS = {
    "pcoa": """\
        <test expect_num_outputs="3">
            <param name="dm" value="dm.moxi" ftype="binary"/>
            <conditional name="samples_data">
                <param name="source" value="table"/>
                <param name="data" value="metadata.tsv" ftype="tabular"/>
            </conditional>
            <conditional name="figure">
                <param name="draw" value="yes"/>
                <param name="groups" value="diet"/>
                <param name="ellipses" value="data"/>
            </conditional>
            <param name="outputs" value="axes"/>
            <output name="part_axes" ftype="tabular">
                <assert_contents>
                    <has_text text="PCoA1"/>
                </assert_contents>
            </output>
            <output name="figure_file" ftype="svg">
                <assert_contents>
                    <has_text text="fibre"/>
                </assert_contents>
            </output>
        </test>
"""
    + "\n".join(
        f"""\
        <test expect_num_outputs="2">
            <param name="dm" value="dm.moxi" ftype="binary"/>
            <conditional name="figure">
                <param name="draw" value="yes"/>
                <param name="format" value="{f}"/>
            </conditional>
            <output name="figure_file" ftype="{f}">
                <assert_contents>
                    {check}
                </assert_contents>
            </output>
        </test>"""
        for f, check in (("pdf", '<has_text text="%PDF-1.4"/>'), ("png", '<has_image_width width="1050"/>'))
    ),
    "plot_composition": """\
        <test expect_num_outputs="2">
            <param name="counts" value="study.biom" ftype="biom1"/>
            <conditional name="samples_data">
                <param name="source" value="study"/>
                <param name="data" value="study.biom" ftype="biom1"/>
                <param name="split" value="visit"/>
            </conditional>
            <conditional name="groups_of">
                <param name="source" value="study"/>
                <param name="rank" value="Phylum"/>
            </conditional>
            <param name="clust" value="none"/>
            <param name="legend" value="false"/>
            <param name="panels" value="first&#10;third"/>
            <param name="shared_axes" value="both"/>
            <output name="figure_file" ftype="svg">
                <assert_contents>
                    <has_text text="third"/>
                    <not_has_text text="Firmicutes"/>
                </assert_contents>
            </output>
            <output name="output" ftype="tabular">
                <assert_contents>
                    <has_text text="Firmicutes"/>
                </assert_contents>
            </output>
        </test>""",
    "plot_ternary": """\
        <test expect_num_outputs="2">
            <param name="counts" value="counts.tsv" ftype="tabular"/>
            <conditional name="samples_data">
                <param name="source" value="table"/>
                <param name="data" value="metadata.tsv" ftype="tabular"/>
                <param name="groups" value="6"/>
            </conditional>
            <param name="labels" value="3"/>
            <output name="figure_file" ftype="svg">
                <assert_contents>
                    <has_text text="clinic C"/>
                </assert_contents>
            </output>
            <output name="output" ftype="tabular">
                <assert_contents>
                    <has_n_lines n="31"/>
                </assert_contents>
            </output>
        </test>""",
    "coda_dendrogram": """\
        <test expect_num_outputs="2">
            <param name="counts" value="counts.tsv" ftype="tabular"/>
            <conditional name="samples_data">
                <param name="source" value="table"/>
                <param name="data" value="metadata.tsv" ftype="tabular"/>
                <param name="groups" value="2"/>
            </conditional>
            <param name="tree" value="tree.nwk" ftype="newick"/>
            <param name="limits" value="-8 8"/>
            <param name="labels" value="0"/>
            <output name="figure_file" ftype="svg">
                <assert_contents>
                    <has_text text="fibre"/>
                    <not_has_text text="Blautia"/>
                </assert_contents>
            </output>
            <output name="output" ftype="tabular">
                <assert_contents>
                    <has_n_lines n="59"/>
                </assert_contents>
            </output>
        </test>""",
    "da_wilcoxon": """\
        <test expect_num_outputs="1">
            <param name="counts" value="study.biom" ftype="biom1"/>
            <conditional name="samples_data">
                <param name="source" value="study"/>
                <param name="data" value="study.biom" ftype="biom1"/>
                <param name="groups" value="diet"/>
            </conditional>
            <output name="output" ftype="tabular">
                <assert_contents>
                    <has_text text="Bacteroides"/>
                </assert_contents>
            </output>
        </test>""",
    "permanova": """\
        <test expect_failure="true" expect_exit_code="2">
            <param name="dm" value="dm.moxi" ftype="binary"/>
            <conditional name="samples_data">
                <param name="source" value="table"/>
                <param name="data" value="metadata.tsv" ftype="tabular"/>
                <param name="formula" value="~ colour"/>
            </conditional>
            <assert_stderr>
                <has_text text="colour"/>
            </assert_stderr>
        </test>""",
    "random_forest": """\
        <test expect_num_outputs="1">
            <param name="counts" value="counts.tsv" ftype="tabular"/>
            <conditional name="samples_data">
                <param name="source" value="table"/>
                <param name="data" value="metadata.tsv" ftype="tabular"/>
                <param name="y" value="2"/>
            </conditional>
            <param name="n_trees" value="20"/>
            <param name="n_folds" value="0"/>
            <param name="max_features" value="0.3 sqrt"/>
            <output name="output" ftype="tabular">
                <assert_contents>
                    <has_n_lines min="2"/>
                </assert_contents>
            </output>
            <assert_command>
                <has_text text="--max_features 0.3 sqrt"/>
            </assert_command>
        </test>""",
}


def citations(fn):
    """DOIs of the function's references: the registry's where it has a row, else its help page's."""
    row = registry_row(fn)[1]
    texts = [common.references()[k] for k in (row or {}).get("citation", "").split() if k in common.references()] if row else []
    found = []
    for t in texts:
        found.append(reference_parts(t))
    page = pages().get(fn, {})

    def walk(content):
        for x in content:
            if isinstance(x, common.Tag):
                if x.name == "doi":
                    found.append(("doi", x.args[0][0]))
                else:
                    for a in x.args:
                        walk(a)

    if not any(found):
        walk(page.get("references", []))
    return list(dict.fromkeys(v for k, v in filter(None, found) if k == "doi"))[:8]


def help_text(fn, left_out):
    page = pages().get(fn, {})
    r = Rst(words)
    head = title(fn)
    out = [head, "=" * (len(head) + 2), "", common.description(fn, r)]
    if fn in ("alpha_div", "beta_div"):
        rows = schema()["registries"][arguments(fn)["metric"]["from"]]
        out += ["", "**Metrics**", ""]
        out += [f"- **{rows[c]['name']}** (``{c}``): {plain(rows[c]['use_when'])}" for c in arguments(fn)["metric"]["choices"]]
    value = r.paragraphs(page.get("value", []))
    value = re.sub(r"^((?:A|a)n? [^:]*of what was drawn), invisibly|^Invisibly, ", lambda m: m[1] or "", value)
    value = re.sub(r"^A mieco result(?: \(see mieco\))?(?: of kind ``[^`]*``)?[:,]? *", "", value).replace("``as.data.frame()``", "The table")
    if value:
        value = value[:1].upper() + value[1:]
        says = "As R's help says it. The data frame is the table here, and all else, attributes too, is in the moxi file."
        if common.draws(fn):
            says = "The figure, as SVG, PDF or PNG, and a table of what it draws. The moxi file has all that R's function returns, as its help says it:"
        out += ["", "**What it gives**", "", says, "", value]
    out += [
        "", "**Files**", "",
        "Tables are tab-separated text with a header. A table of counts may also be a BIOM table (JSON or text; "
        "not HDF5: ``biom convert --to-json`` first) or a `moxi <https://github.com/cmmr/moxi>`_ file, which holds a whole study: counts, metadata, "
        "taxonomy and tree. The result as a moxi file goes into other mieco tools, "
        "and into R and Python. Galaxy has no datatype of its own for moxi: such files are ``binary``.",
    ]  # fmt: skip
    if left_out:
        out += ["", "**Not offered here**", ""]
        out += [f"- ``{n}``: {plain(why)}" for n, why in left_out.items()]
    out += ["", f"The function's own page: https://cmmr.github.io/mieco/reference/{page.get('file', fn)}.html"]
    text = "\n".join(out)
    text = re.sub(r"(``[^`\n]+``)(\w?)", lambda m: m[1] + (f"\\ {m[2]}" if m[2] else ""), text)  # `x`s
    return re.sub(r"\n{3,}", "\n\n", text).replace("]]>", "]] >")


def tool(fn):
    items, left_out = form(fn)
    choice, output_xml, output_lines = outputs(fn)
    if draws(fn):
        items.append(figure_part(fn))
    elif common.draws(fn):
        items.append(drawing_part())
    shown = [*items, *([choice] if choice else [])]
    command = [line for x in items for line in x.lines("")]
    uses_columns = any("column '" in line for line in command)
    body, n = tests(fn, items, choice)
    if not n:
        body = ["        <!-- No test: " + calls.NONE[fn] + " -->"]
    dois = citations(fn)
    kind = {"alpha_div": "alpha diversity", "beta_div": "beta diversity"}.get(fn, fn)
    says = title(fn)
    out = [
        f'<tool id="mieco_{fn}" name="mieco {kind}" version="@TOOL_VERSION@+galaxy@VERSION_SUFFIX@" profile="@PROFILE@">',
        f"    <description>{escape(says[:1].lower() + says[1:] if re.match(r'[A-Z][a-z]+ [a-z]', says) else says)}</description>",
        "    <!-- Written by data-raw/bindings/galaxy_tools.py of github.com/cmmr/mieco: do not edit by hand. -->",
        "    <macros>",
        "        <import>macros.xml</import>",
        "    </macros>",
        '    <expand macro="xrefs"/>',
        '    <expand macro="requirements"/>',
        "    <version_command>mieco --version</version_command>",
        '    <command detect_errors="exit_code"><![CDATA[',
        *(["@COLUMN@"] if uses_columns else []),
        f"mieco {fn}",
        *("    " + line for line in command),
        *("    " + line for line in output_lines),
        '    --cpus "\\${GALAXY_SLOTS:-1}"',
        "    ]]></command>",
        "    <inputs>",
        *(line for x in shown for line in x.xml("        ")),
        "    </inputs>",
        "    <outputs>",
        *("        " + line for line in output_xml),
        "    </outputs>",
        "    <tests>",
        *body,
        *([MORE_TESTS[fn]] if fn in MORE_TESTS else []),
        "    </tests>",
        "    <help><![CDATA[",
        help_text(fn, left_out),
        "    ]]></help>",
        '    <expand macro="citations">',
        *(f'        <citation type="doi">{escape(d)}</citation>' for d in dois),
        "    </expand>",
        "</tool>",
    ]
    text = "\n".join(line.rstrip() for line in out) + "\n"
    return re.sub(r' default="None"', "", text)


CONVERT = """\
<tool id="mieco_convert" name="mieco convert" version="@TOOL_VERSION@+galaxy@VERSION_SUFFIX@" profile="@PROFILE@">
    <description>a table of counts, its metadata and its tree to moxi, BIOM or text</description>
    <!-- Written by data-raw/bindings/galaxy_tools.py of github.com/cmmr/mieco: do not edit by hand. -->
    <macros>
        <import>macros.xml</import>
    </macros>
    <expand macro="xrefs"/>
    <expand macro="requirements"/>
    <version_command>mieco --version</version_command>
    <command detect_errors="exit_code"><![CDATA[
mieco convert
    --counts '$counts'
    #if str($samples) == 'rows'
        --samples rows
    #end if
    #if $data
        --data '$data'
    #end if
    #if $tree
        --tree '$tree'
    #end if
    --to $to
    --out '$out'
    ]]></command>
    <inputs>
        <param argument="--counts" type="data" format="tabular,biom1,binary" label="Table of counts" help="Tab-separated text, a BIOM table (JSON or text, not HDF5) or a moxi file."/>
        <param name="samples" type="select" label="Samples are in the table's" help="Of a table of text. A BIOM table and a moxi file say it themselves.">
            <option value="columns" selected="true">columns, features in rows</option>
            <option value="rows">rows, features in columns</option>
        </param>
        <param argument="--data" type="data" format="tabular" optional="true" label="Metadata of the samples" help="In place of what the file has."/>
        <param argument="--tree" type="data" format="newick" optional="true" label="Tree" help="In place of what the file has."/>
        <param argument="--to" type="select" label="Write">
            <option value="moxi" selected="true">moxi: the whole study in one file, for the other mieco tools</option>
            <option value="biom">BIOM 1.0 (JSON)</option>
            <option value="table">BIOM's table of text: counts and taxonomy</option>
        </param>
    </inputs>
    <outputs>
        <data name="out" format="binary" label="${tool.name} on ${on_string}: ${to}">
            <change_format>
                <when input="to" value="biom" format="biom1"/>
                <when input="to" value="table" format="tabular"/>
            </change_format>
        </data>
    </outputs>
    <tests>
        <test expect_num_outputs="1">
            <param name="counts" value="counts.tsv" ftype="tabular"/>
            <param name="data" value="metadata.tsv" ftype="tabular"/>
            <param name="tree" value="tree.nwk" ftype="newick"/>
            <param name="to" value="moxi"/>
            <output name="out" ftype="binary">
                <assert_contents>
                    <has_size min="2000"/>
                </assert_contents>
            </output>
        </test>
        <test expect_num_outputs="1">
            <param name="counts" value="study.biom" ftype="biom1"/>
            <param name="to" value="table"/>
            <output name="out" ftype="tabular">
                <assert_contents>
                    <has_text text="Bacteroides"/>
                    <has_text text="#OTU ID"/>
                    <has_n_lines n="32"/>
                </assert_contents>
            </output>
        </test>
    </tests>
    <help><![CDATA[
Table of counts to moxi, BIOM or text
=====================================

A `moxi <https://github.com/cmmr/moxi>`_ file holds a study: its counts, the metadata of its samples, the
taxonomy and the tree of its features. Given such a file as the table of counts, the other mieco tools find its
tree and taxonomy themselves, and its metadata by name.

HDF5 (BIOM 2) is not read: ``biom convert --to-json`` first.
    ]]></help>
    <expand macro="citations"/>
</tool>
"""


PREDICT = """\
<tool id="mieco_predict" name="mieco predict" version="@TOOL_VERSION@+galaxy@VERSION_SUFFIX@" profile="@PROFILE@">
    <description>classes or values of new samples by a fitted model</description>
    <!-- Written by data-raw/bindings/galaxy_tools.py of github.com/cmmr/mieco: do not edit by hand. -->
    <macros>
        <import>macros.xml</import>
        <xml name="counts">
            <param argument="--counts" type="data" format="tabular,biom1,binary" label="Table of counts of the new samples" help="Tab-separated text, a BIOM table (JSON or text, not HDF5) or a moxi file, with the features that the model was fitted to."/>
        </xml>
        <xml name="n_axes">
            <param argument="--n_axes" type="integer" optional="true" min="1" label="Components to use" help="Empty: all of the model's."/>
            <param argument="--prediction" type="select" label="How a group is assigned">
                <option value="max" selected="true">max: the largest predicted dummy variable</option>
                <option value="centroids">centroids: the nearest centroid of a group</option>
                <option value="mahalanobis">mahalanobis: the nearest in Mahalanobis distance</option>
            </param>
        </xml>
    </macros>
    <expand macro="xrefs"/>
    <expand macro="requirements"/>
    <version_command>mieco --version</version_command>
    <command detect_errors="exit_code"><![CDATA[
mieco predict
    --model '$model'
    #if str($of.made_by) == 'diablo'
        --counts
        #for $one in $of.blocks
            '$one.name=$one.table'
        #end for
        --vote $of.vote
    #else
        --counts '$of.counts'
    #end if
    #if str($of.made_by) in ['splsda', 'diablo']
        #if str($of.n_axes) != ''
            --n_axes $of.n_axes
        #end if
        --prediction $of.prediction
    #end if
    #if str($of.made_by) == 'regression'
        #if $of.data
            --data '$of.data'
        #end if
        #if $of.given
            --given '$of.given'
        #end if
    #end if
    --type $of.type
    #if str($samples) == 'rows'
        --samples rows
    #end if
    --out '$output'
    #if $outputs and 'result' in str($outputs).split(',')
        --result '$result_moxi'
    #end if
    --cpus "\\${GALAXY_SLOTS:-1}"
    ]]></command>
    <inputs>
        <param argument="--model" type="data" format="binary" label="Fitted model" help="The result, a moxi file, of the tool that fitted it."/>
        <conditional name="of">
            <param name="made_by" type="select" label="The model was fitted by">
                <option value="random_forest" selected="true">random_forest</option>
                <option value="regression">coda_lasso, coda_lasso_pairwise or elastic_net</option>
                <option value="splsda">splsda</option>
                <option value="diablo">diablo</option>
            </param>
            <when value="random_forest">
                <expand macro="counts"/>
                <param argument="--type" type="select" label="Predict" help="A forest of numbers predicts numbers, whatever is chosen.">
                    <option value="class" selected="true">class: each sample's class</option>
                    <option value="prob">prob: the probability of each class</option>
                </param>
            </when>
            <when value="regression">
                <expand macro="counts"/>
                <param argument="--type" type="select" label="Predict">
                    <option value="link" selected="true">link: the linear predictor (the log odds, for two classes)</option>
                    <option value="response">response: the probability of the second class, or the value</option>
                </param>
                <param argument="--data" type="data" format="tabular" optional="true" label="Metadata of the new samples" help="For a model that adjusted for covariates (given) by their columns' names or a formula. A moxi or BIOM file of the counts may have it itself."/>
                <param argument="--given" type="data" format="tabular" optional="true" label="Covariates of the new samples" help="For a model whose covariates (given) were a table of their own: the same columns."/>
            </when>
            <when value="splsda">
                <expand macro="counts"/>
                <expand macro="n_axes"/>
                <param argument="--type" type="select" label="Predict">
                    <option value="class" selected="true">class: each sample's group</option>
                    <option value="scores">scores: the samples' scores on the components</option>
                    <option value="dummy">dummy: the predicted dummy variable of each group</option>
                </param>
            </when>
            <when value="diablo">
                <repeat name="blocks" title="Block" min="1" help="A table of the new samples for each block of the model. One that is left out has no vote.">
                    <param name="name" type="text" optional="false" label="Name of the block" help="As it was when the model was fitted.">
                        <validator type="regex" message="Letters, digits and _, beginning with a letter">^[A-Za-z][A-Za-z0-9_]*$</validator>
                    </param>
                    <param name="table" type="data" format="tabular,biom1,binary" label="Table of counts"/>
                </repeat>
                <expand macro="n_axes"/>
                <param argument="--vote" type="select" label="How the blocks' groups are combined">
                    <option value="weighted" selected="true">weighted: each block's vote by its weight</option>
                    <option value="majority">majority</option>
                </param>
                <param argument="--type" type="select" label="Predict">
                    <option value="class" selected="true">class: each sample's group, by the vote</option>
                    <option value="blocks">blocks: the group by each block</option>
                    <option value="scores">scores: the samples' scores on each block's components</option>
                    <option value="dummy">dummy: each block's predicted dummy variables</option>
                </param>
            </when>
        </conditional>
        <param name="samples" type="select" label="Samples are in the table's" help="Of a table of text. A BIOM table and a moxi file say it themselves.">
            <option value="columns" selected="true">columns, features in rows</option>
            <option value="rows">rows, features in columns</option>
        </param>
        <param name="outputs" type="select" multiple="true" optional="true" label="Also write" help="The table of predictions is always written.">
            <option value="result">The predictions and the new samples' study, as a moxi file: for R or Python</option>
        </param>
    </inputs>
    <outputs>
        <data name="output" format="tabular" label="${tool.name} on ${on_string}"/>
        <data name="result_moxi" format="binary" label="${tool.name} on ${on_string}: result (moxi)">
            <filter>outputs and 'result' in outputs</filter>
        </data>
    </outputs>
    <tests>
        <test expect_num_outputs="2">
            <param name="model" value="model.moxi" ftype="binary"/>
            <conditional name="of">
                <param name="made_by" value="random_forest"/>
                <param name="counts" value="counts.tsv" ftype="tabular"/>
                <param name="type" value="prob"/>
            </conditional>
            <param name="outputs" value="result"/>
            <output name="output" ftype="tabular">
                <assert_contents>
                    <has_n_lines n="@N_LINES@"/>
                    <has_n_columns n="3"/>
                    <has_text text="sample"/>
                </assert_contents>
            </output>
            <output name="result_moxi" ftype="binary">
                <assert_contents>
                    <has_size min="200"/>
                </assert_contents>
            </output>
            <assert_command>
                <has_text text="--type prob"/>
            </assert_command>
        </test>
        <!-- A result that is no model. -->
        <test expect_failure="true">
            <param name="model" value="dm.moxi" ftype="binary"/>
            <conditional name="of">
                <param name="made_by" value="random_forest"/>
                <param name="counts" value="counts.tsv" ftype="tabular"/>
            </conditional>
            <assert_stderr>
                <has_text text="is not a fitted model"/>
            </assert_stderr>
        </test>
    </tests>
    <help><![CDATA[
What a fitted model says of new samples
=======================================

The model is the result, as a moxi file, of random_forest, coda_lasso, coda_lasso_pairwise, elastic_net, splsda or
diablo (written where "The whole result, as a moxi file" was chosen there). The table of the new samples has the
features that the model was fitted to, in any order, and is normalized as the model's was.

**What it gives**

A table with a row per new sample: its name, and what is predicted, or a column per class, component or block. For the
scores and the dummy variables of diablo, a row per block and sample.

The function's own page: https://cmmr.github.io/mieco/reference/predict.mieco.html
    ]]></help>
    <expand macro="citations"/>
</tool>
"""


def predict():
    n = len(common.read(f"{FOLDER}/test-data/counts.tsv").splitlines()[0].split("\t"))  # The header, and a line per sample.
    return PREDICT.replace("@N_LINES@", str(n))


def macros():
    v = common.version()
    return f"""\
<macros>
    <!-- Written by data-raw/bindings/galaxy_tools.py of github.com/cmmr/mieco: do not edit by hand. -->
    <token name="@TOOL_VERSION@">{v}</token>
    <token name="@VERSION_SUFFIX@">{REVISION}</token>
    <token name="@PROFILE@">{PROFILE}</token>
    <!-- The name of a column of a table, by its number: its field of the first line, without the quotes that a table may have. -->
    <token name="@COLUMN@"><![CDATA[
column() {{ head -n 1 "\\$1" | cut -f "\\$2" | tr -d '\\r' | sed -e 's/^"\\(.*\\)"\\$/\\1/' -e 's/""/"/g'; }} &&
    ]]></token>
    <xml name="requirements">
        <requirements>
            <requirement type="package" version="@TOOL_VERSION@">mieco</requirement>
        </requirements>
    </xml>
    <xml name="xrefs">
        <edam_topics>
            <edam_topic>topic_3697</edam_topic>
        </edam_topics>
        <edam_operations>
            <edam_operation>operation_2238</edam_operation>
        </edam_operations>
    </xml>
    <!-- Formulas have ~, | and backticks. -->
    <xml name="sanitize">
        <sanitizer invalid_char="">
            <valid initial="string.printable">
                <remove value="&apos;"/>
            </valid>
            <mapping initial="none">
                <add source="&apos;" target="&apos;&quot;&apos;&quot;&apos;"/>
            </mapping>
        </sanitizer>
    </xml>
    <xml name="citations">
        <citations>
            <citation type="bibtex">
@misc{{mieco,
  author = {{Smith, Daniel P.}},
  title  = {{mieco: Parallel and Memory-Efficient Microbial Ecology Analysis}},
  year   = {{2026}},
  url    = {{https://github.com/cmmr/mieco}}
}}
            </citation>
            <yield/>
        </citations>
    </xml>
</macros>
"""


# The user of the Tool Shed whose repositories the tools are: the project's own, not IUC's.
OWNER = "dansmith01"

SHED = f"""\
# Written by data-raw/bindings/galaxy_tools.py: do not edit by hand.
# A repository of the Tool Shed for each tool, and one that installs them all.
# Published from github.com/cmmr/mieco by its owner: plans/packaging.md, "Galaxy".
name: mieco
owner: {OWNER}
description: Microbial ecology statistics
long_description: |
  Diversity, distances, ordination, PERMANOVA and its kin, differential abundance,
  networks and more, computed in parallel C by mieco (https://github.com/cmmr/mieco).
homepage_url: https://cmmr.github.io/mieco/
remote_repository_url: https://github.com/cmmr/mieco/tree/main/galaxy
type: unrestricted
categories:
  - Metagenomics
  - Statistics
auto_tool_repositories:
  name_template: "{{{{ tool_id }}}}"
  description_template: "{{{{ tool_name }}}}: {{{{ description }}}}"
suite:
  name: suite_mieco
  description: "All of mieco's tools: microbial ecology statistics"
"""


def tools():
    metrics = {m for m in native() if (registry_row(m)[0] or "").startswith("metrics:")}
    return [fn for fn in native() if fn not in metrics | BY_NAME | ABOUT]


def files():
    out = {f"{FOLDER}/mieco_{fn}.xml": tool(fn) for fn in tools()}
    out[f"{FOLDER}/mieco_convert.xml"] = CONVERT
    out[f"{FOLDER}/mieco_predict.xml"] = predict()
    out[f"{FOLDER}/macros.xml"] = macros()
    out[f"{FOLDER}/.shed.yml"] = SHED
    return out


def main():
    check = "--check" in sys.argv[1:]
    stale = common.write_all(files(), FOLDER, check, keep=(f"{FOLDER}/test-data/",))
    if check and stale:
        raise SystemExit("Not as data-raw/bindings/galaxy_tools.py writes them: " + ", ".join(stale) + ". Run it.")


if __name__ == "__main__":
    main()
