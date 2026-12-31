# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""What every generator of data-raw/bindings/ reads, and nothing of R's is run for it:

* ``inst/schema/schema.json``: arguments, types, limits, choices, rules, kinds of result
* ``man/*.Rd``: each function's title, description, value and references
* ``R/topics.r``: the topic that each function is under
* ``R/references.r``: the references, by key
* ``src/cli/schema_data.c``: the functions that the core has, and so every binding
* ``src/core/study_keys.c``: the arguments that a study's keys stand for

plans/packaging.md says what is made of it.
"""

import functools
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def read(path):
    return (ROOT / path).read_text(encoding="utf-8")


# ---------------------------------------------------------------- the schema


@functools.lru_cache(maxsize=None)
def schema():
    return json.loads(read("inst/schema/schema.json"))


# `mieco predict` is a command and no function, so it isn't in schema.json (`mieco schema predict` describes
# it): the files that it takes. What else it takes depends on the kind of the model.
PREDICT = {
    "counts": {"name": "counts", "type": "counts", "required": True, "desc": "The new samples, with the features that the model was fitted to."},
    "model": {
        "name": "model", "type": "result", "required": True,
        "desc": "The fitted model, of random_forest, coda_lasso, coda_lasso_pairwise, elastic_net, splsda or diablo.",
    },
    "data": {"name": "data", "type": "metadata", "default": None, "desc": "Metadata of the new samples, for a model that was fitted with covariates (given)."},
}  # fmt: skip


def entry(fn):
    return {"fn": fn, "returns": {}} if fn == "predict" else schema()["functions"][fn]


def look_up(keys):
    """The arguments of a list of the schema's keys, by name."""
    all = schema()["arguments"]
    return {all[key]["name"]: all[key] for key in keys}


@functools.lru_cache(maxsize=None)
def arguments(fn):
    if fn == "predict":
        return PREDICT
    out = look_up(entry(fn)["params"])
    # `...` that takes arguments of another function (`choices` of those of `via`: the forest's settings
    # of feature_volatility()): these, with the default that they have here, in its place.
    dots = out.get("...", {})
    if "via" in dots and "choices" in dots:
        del out["..."]
        own, default = arguments(dots["via"]), dots.get("default", {})
        out |= {name: {**own[name], **({"default": default[name]} if name in default else {})} for name in dots["choices"]}
    return out


@functools.lru_cache(maxsize=None)
def native():
    """The functions that the core runs and a command has, in order: the C program's list, without
    its plots of a result (``plot_scatter``), which are ``Result.plot()`` in Python and ``--plot`` elsewhere,
    and without ``predict``, which is no function: ``Result.predict()`` in Python, and a wrapper of its
    own in galaxy_tools.py and nfcore_modules.py."""
    text = read("src/cli/schema_data.c")
    table = text[text.index("CLI_FNS[]") :]
    fns = re.findall(r'^  \{ "([A-Za-z0-9_]+)"', table[: table.index("\n};")], re.M)
    if "predict" in fns:
        fns.remove("predict")
    if len(fns) < 200 or set(fns) - set(schema()["functions"]):
        raise SystemExit("data-raw/bindings/common.py: the list of functions in src/cli/schema_data.c isn't as it was.")
    return tuple(sorted(fn for fn in fns if "kinds" not in entry(fn)))


def draws(fn):
    """Whether it draws a figure, of what it makes of a table (``plot_composition``)."""
    return bool(entry(fn)["returns"].get("figure"))


@functools.lru_cache(maxsize=None)
def keyed():
    """The arguments that a study's keys stand for where a call lacks them: KEY_ARGS of the core."""
    text = read("src/core/study_keys.c")
    table = text[text.index("KEY_ARGS[] = {") :]
    return tuple(re.findall(r'\{ "(\w+)", MI_KEY_\w+ \}', table[: table.index("};")]))


def by_key(name):
    """Whether a call that lacks the argument takes it from such a study."""
    return name in keyed()


def version():
    return schema()["mieco"]


def kinds(fn):
    return entry(fn)["returns"].get("kind", [])


def parts(fn):
    return entry(fn)["returns"].get("parts", [])


def registry_row(fn):
    """The row of a metric or a method: (registry's name, row), or (None, None)."""
    for name, rows in schema()["registries"].items():
        if name in ("wrappers", "norms", "gradients"):
            continue
        for id, row in rows.items():
            if row.get("fn") == fn:
                return name, row
    return None, None


# ---------------------------------------------------------------- topics


@functools.lru_cache(maxsize=None)
def topics():
    """{function: (page of the reference, key of its section, task)}, and {key: (heading, text)}."""
    text = read("R/topics.r")
    rows = text[text.index("TOPICS <-") :]
    out = {}
    for line in rows[: rows.index('\n  " )')].splitlines()[8:]:
        cells = [c.strip().strip('\\"') for c in line.split(",")]
        if len(cells) >= 5 and re.fullmatch(r"[A-Za-z0-9_.]+", cells[0]):
            out[cells[0]] = (cells[1], cells[2], cells[3])
    sections = text[text.index("TOPIC_SECTIONS <-") :]

    def vector(name):
        body = sections[re.search(rf"^  {name} +=", sections, re.M).end() :]
        body = body[: re.search(r"'\s*\)", body).end()]
        return [re.sub(r"\\(.)", r"\1", s) for s in re.findall(r"'((?:[^'\\]|\\.)*)'", body)]

    keys = vector("key")
    return out, dict(zip(keys, zip(vector("heading"), vector("desc"))))


def group(fn):
    """The topic at the first level that the function is under."""
    return topics()[0]["predict.mieco" if fn == "predict" else fn][1].split("/")[0]


def headings():
    return {key: heading for key, (heading, _) in topics()[1].items()}


# ---------------------------------------------------------------- references


@functools.lru_cache(maxsize=None)
def references():
    """R/references.r: {key: text}, in markdown."""
    text = read("R/references.r")
    body = text[text.index("REFERENCES <- c(") :]
    out = {}
    for key, s in re.findall(r'^  ([a-z0-9]+) = "((?:[^"\\]|\\.)*)"', body, re.M):
        s = re.sub(r"\\u([0-9a-f]{4})", lambda m: chr(int(m[1], 16)), s)
        out[key] = re.sub(r"\\(.)", r"\1", s)
    if len(out) < 500:
        raise SystemExit("data-raw/bindings/common.py: R/references.r isn't as it was.")
    return out


def reference_parts(text):
    """The DOI, or else the address, of a reference: (kind, value), or None."""
    for kind in ("doi", "url"):
        m = re.search(rf"\\{kind}\{{([^}}]+)\}}", text)
        if m:
            return kind, m[1]
    return None


# ---------------------------------------------------------------- the help pages


class Tag:
    """A macro of Rd: its name, its optional argument, and its arguments, each a list of texts and tags."""

    def __init__(self, name, option=None, args=()):
        self.name, self.option, self.args = name, option, list(args)


# Macros and how many arguments they take; others take none.
ARITY = dict(
    name=1, alias=1, title=1, description=1, details=1, value=1, usage=1, arguments=1, examples=1, seealso=1, references=1, section=2,
    concept=1, keyword=1, docType=1, format=1, source=1, note=1, author=1, code=1, link=1, eqn=1, deqn=1, strong=1, emph=1, itemize=1,
    enumerate=1, describe=1, tabular=2, doi=1, url=1, href=2, pkg=1, verb=1, preformatted=1, out=1, subsection=2, dontrun=1,
    donttest=1, sQuote=1, dQuote=1, var=1, env=1, file=1, email=1, bold=1, method=2, S3method=2, special=1, figure=1, acronym=1, cite=1,
    ifelse=3, Sexpr=1, samp=1, dfn=1, kbd=1, option=1, command=1,
)  # fmt: skip
ARITY["if"] = 2
VERBATIM = {"eqn", "deqn", "verb", "preformatted", "out", "url", "doi", "usage", "examples"}


class Rd:
    def __init__(self, text):
        self.s, self.i = text, 0

    def group(self, verbatim=False):
        """From an opening brace to its closing one."""
        assert self.s[self.i] == "{"
        self.i += 1
        out = self.raw() if verbatim else self.content()
        self.i += 1
        return out

    def raw(self):
        """Braces matched, escapes undone, comments out."""
        depth, out = 0, []
        while self.i < len(self.s):
            c = self.s[self.i]
            if c == "\\" and self.i + 1 < len(self.s) and self.s[self.i + 1] in "\\%{}":
                n = self.s[self.i + 1]
                out.append(n if n in "%\\" else "\\" + n)
                self.i += 2
                continue
            if c == "}" and not depth:
                break
            depth += (c == "{") - (c == "}")
            out.append(c)
            self.i += 1
        return ["".join(out)]

    def content(self):
        out, buf = [], []

        def flush():
            if buf:
                out.append("".join(buf))
                buf.clear()

        while self.i < len(self.s):
            c = self.s[self.i]
            if c == "}":
                break
            if c == "{":
                flush()
                out += self.group()
                continue
            if c == "%":
                end = self.s.find("\n", self.i)
                self.i = len(self.s) if end < 0 else end
                continue
            if c != "\\":
                buf.append(c)
                self.i += 1
                continue
            m = re.compile(r"\\([A-Za-z]+[A-Za-z0-9]*)").match(self.s, self.i)
            if not m:
                buf.append(self.s[self.i + 1])
                self.i += 2
                continue
            name = m[1]
            self.i = m.end()
            flush()
            tag = Tag(name)
            if name == "item":
                # In a list, followed by text; in \arguments and \describe, by two groups.
                if self.i < len(self.s) and self.s[self.i] == "{":
                    tag.args.append(self.group())
                    while self.i < len(self.s) and self.s[self.i] in " \n":
                        self.i += 1
                    if self.i < len(self.s) and self.s[self.i] == "{":
                        tag.args.append(self.group())
                out.append(tag)
                continue
            if name in ("dots", "ldots"):
                out.append("...")
                if self.s[self.i : self.i + 2] == "{}":
                    self.i += 2
                continue
            if name in ("R", "tab", "cr"):
                out.append("R" if name == "R" else tag)
                if self.s[self.i : self.i + 2] == "{}":
                    self.i += 2
                continue
            if self.s[self.i : self.i + 1] == "[":
                end = self.s.index("]", self.i)
                tag.option = self.s[self.i + 1 : end]
                self.i = end + 1
            for k in range(ARITY.get(name, 1)):
                if k:
                    while self.s[self.i] in " \n":
                        self.i += 1
                if self.s[self.i : self.i + 1] == "{":
                    tag.args.append(self.group(name in VERBATIM))
            if name in ("eqn", "deqn") and self.s[self.i : self.i + 1] == "{":
                tag.args.append(self.group(True))  # as text
            out.append(tag)
        flush()
        return out


@functools.lru_cache(maxsize=None)
def pages():
    """{alias: {section's name: content}} of every help page."""
    out = {}
    for path in sorted((ROOT / "man").glob("*.Rd")):
        page = {"references": [], "file": path.stem}
        aliases = []
        for tag in Rd(path.read_text(encoding="utf-8")).content():
            if not isinstance(tag, Tag):
                continue
            if tag.name == "alias":
                aliases.append(tag.args[0][0])
            elif tag.name in ("title", "description", "details", "value", "references", "examples"):
                page[tag.name] = tag.args[0]
        for a in aliases:
            out[a] = page
    out["predict"] = out["predict.mieco"]
    return out


class Text:
    """Rd as text: markdown here; what differs elsewhere, a class of its own changes."""

    bullet = "- "

    def __init__(self, words=lambda s: s):
        self.words = words  # what is done to what is in \code{}

    def code(self, s):
        return f"`{s}`" if s.strip() else s

    def text(self, s):
        """What is in no macro."""
        return s

    def strong(self, s):
        return f"**{s}**" if s.strip() else s

    def emph(self, s):
        return f"*{s}*" if s.strip() else s

    def link(self, kind, value):
        return f"https://doi.org/{value}" if kind == "doi" else value

    def block(self, s):
        return "\n\n" + "\n".join("    " + line for line in s.strip("\n").splitlines()) + "\n\n"

    def plain(self, content):
        """Text alone, of what is in \\code{}."""
        out = []
        for x in content:
            if isinstance(x, str):
                out.append(x)
            elif x.args:
                out.append(self.plain(x.args[0]))
        return "".join(out)

    def items(self, content, numbered=False):
        """A list's items, each a paragraph of its own under a bullet."""
        found, lead = [], []
        for x in content:
            if isinstance(x, Tag) and x.name == "item":
                found.append((x, []))
            else:
                (found[-1][1] if found else lead).append(x)
        out = []
        for n, (tag, rest) in enumerate(found, 1):
            text = self.paragraphs(tag.args[1] if len(tag.args) > 1 else rest)
            if len(tag.args) > 1:
                text = f"{self.inline(tag.args[0]).strip()}: {text}"
            mark = f"{n}. " if numbered else self.bullet
            lines = "\n".join(p for p in text.split("\n") if p.strip()).splitlines()
            out.append(mark + ("\n" + " " * len(mark)).join(lines))
        return "\n\n" + "\n".join(out) + "\n\n"

    def table(self, content):
        rows, row, cell = [], [], []
        for x in content:
            if isinstance(x, Tag) and x.name in ("tab", "cr"):
                row.append(self.inline(cell).strip())
                cell = []
                if x.name == "cr":
                    rows.append(row)
                    row = []
            else:
                cell.append(x)
        if row or self.inline(cell).strip():
            rows.append(row + [self.inline(cell).strip()])
        return "\n\n" + "\n".join(self.bullet + ": ".join([r[0], "; ".join(c for c in r[1:] if c)]) for r in rows if any(r)) + "\n\n"

    def math(self, tag):
        text = tag.args[1][0] if len(tag.args) > 1 else tag.args[0][0]
        return self.text(self.emph_math(" ".join(text.split())))

    # LaTeX that has a letter or a word of its own.
    SIGNS = {
        "alpha": "α", "beta": "β", "gamma": "γ", "delta": "δ", "lambda": "λ", "mu": "μ", "sigma": "σ", "rho": "ρ", "tau": "τ", "theta": "θ",
        "omega": "ω", "chi": "χ", "phi": "φ", "epsilon": "ε", "pi": "π", "eta": "η", "times": "×", "cdot": "·", "leq": "≤", "le": "≤",
        "geq": "≥", "ge": "≥", "neq": "≠", "infty": "∞", "sum": "Σ", "sqrt": "√", "approx": "≈", "pm": "±", "in": "in", "to": "→", "log": "log",
        "exp": "exp", "min": "min", "max": "max", "ldots": "...", "dots": "...", "Delta": "Δ", "Sigma": "Σ", "Phi": "Φ", "ell": "l", "sim": "~",
        "ln": "ln", "quad": " ", "left": "", "right": "", "zeta": "ζ", "kappa": "κ", "nu": "ν", "psi": "ψ", "xi": "ξ", "Gamma": "Γ", "mid": "|",
        "cap": "∩", "cup": "∪", "circ": "°", "propto": "∝", "ll": "≪", "gg": "≫", "prod": "Π", "Lambda": "Λ",
    }  # fmt: skip

    def emph_math(self, s):
        s = re.sub(r"\\(?:text|mathrm|textrm|mathbf|mathit|operatorname|mathcal)\{([^{}]*)\}", r"\1", s)
        s = re.sub(r"\\(?:bar|overline)\{?([A-Za-z])\}?", "\\1\u0304", s)
        s = re.sub(r"\\hat\{?([A-Za-z])\}?", "\\1\u0302", s)
        for _ in range(3):
            s = re.sub(r"\\frac\{([^{}]*)\}\{([^{}]*)\}", lambda m: f"({m[1]}) / ({m[2]})" if len(m[1]) > 1 else f"{m[1]} / {m[2]}", s)
            s = re.sub(r"\\sqrt\{([^{}]*)\}", r"√(\1)", s)
            s = re.sub(r"([_^])\{([^{}])\}", r"\1\2", s)
            s = re.sub(r"([_^])\{([^{}]*)\}", r"\1(\2)", s)
        s = re.sub(r"\\times\b ?", "× ", s)
        s = re.sub(r"\\([A-Za-z]+) ?", lambda m: self.SIGNS.get(m[1], m[1]), s)
        s = re.sub(r"\\([,;:!{}% ])", lambda m: m[1] if m[1] in "{}%" else " ", s)
        return " ".join(s.replace("^2", "²").replace("^3", "³").split())

    def inline(self, content):
        out = []
        for x in content:
            if isinstance(x, str):
                out.append(self.text(x))
                continue
            n, a = x.name, x.args
            if n in ("code", "verb", "samp", "env", "file", "kbd", "option", "command"):
                out.append(self.code(self.words(self.plain(a[0]))))
            elif n in ("link", "var", "acronym", "cite", "sQuote", "dfn"):
                out.append(self.inline(a[0]))
            elif n in ("strong", "bold", "pkg"):
                out.append(self.strong(self.inline(a[0])) if n != "pkg" else self.inline(a[0]))
            elif n == "emph":
                out.append(self.emph(self.inline(a[0])))
            elif n == "dQuote":
                out.append(f'"{self.inline(a[0])}"')
            elif n in ("doi", "url"):
                out.append(self.link(n, a[0][0]))
            elif n == "href":
                out.append(self.inline(a[1]))
            elif n in ("eqn", "deqn"):
                out.append(self.math(x))
            elif n in ("itemize", "enumerate", "describe"):
                out.append(self.items(a[0], n == "enumerate"))
            elif n == "tabular":
                out.append(self.table(a[1]))
            elif n == "preformatted":
                out.append(self.block(a[0][0]))
            elif n in ("section", "subsection"):
                out.append("\n\n" + self.strong(self.inline(a[0]).strip() + ".") + " " + self.inline(a[1]) + "\n\n")
            elif n in ("if", "out", "ifelse", "figure", "Sexpr", "item"):
                pass
            else:
                raise SystemExit(f"data-raw/bindings/common.py: \\{n} of Rd is not known.")
        return "".join(out)

    def paragraphs(self, content):
        """The text with its paragraphs apart, each on one line but for lists and code."""
        out = []
        for p in re.split(r"\n[ \t]*\n+", self.inline(content)):
            if not p.strip():
                continue
            if p.startswith("    ") or re.match(r"(?:[-*] |\d+\. )", p.lstrip("\n")):
                lines = []
                for line in p.strip("\n").splitlines():
                    if lines and not re.match(r"(?:    |[-*] |\d+\. )", line) and not p.startswith("    "):
                        lines[-1] += " " + line.strip()
                    else:
                        lines.append(line.rstrip())
                out.append("\n".join(lines))
            else:
                out.append(" ".join(p.split()))
        return "\n\n".join(out)


def description(fn, text):
    """The page's description as ``text``, a Text, has it: with the list that it ends by announcing ("It has
    two modes:"), which roxygen puts first in the details."""
    page = pages().get(fn, {})
    out = text.paragraphs(page.get("description", []))
    if out.endswith(":"):
        out += "\n\n" + next((text.paragraphs([x]) for x in page.get("details", []) if isinstance(x, Tag)), "")
    return out.strip()


def title(fn):
    """The name of a method or metric, or else its page's title: in one line, without a full stop."""
    _, row = registry_row(fn)
    page = pages().get(fn)
    own = Text().inline(page["title"]) if page else fn
    # A page that several functions share is titled for all of them.
    shared = page is not None and sum(1 for f in native() if pages().get(f) is page) > 1
    if row is not None and (shared or not page):
        own = row["name"]
    return " ".join(own.split()).rstrip(".")


# ---------------------------------------------------------------- files


def write_all(files, folder, check, keep=()):
    """Write {path under the root: text}, and take away what is in ``folder`` and is not made here.

    With ``check``, nothing is written: the paths that aren't as they should be are returned.
    """
    stale = []
    folder = ROOT / folder
    for path, text in files.items():
        p = ROOT / path
        data = text if isinstance(text, bytes) else text.encode("utf-8")
        if p.exists() and p.read_bytes() == data:
            continue
        stale.append(path)
        if not check:
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(data)
    if folder.is_dir():
        for p in sorted(folder.rglob("*")):
            own = p.relative_to(ROOT).as_posix()
            if p.is_file() and own not in files and not any(own.startswith(k) for k in keep) and "__pycache__" not in own:
                stale.append(own)
                if not check:
                    p.unlink()
        if not check:
            for p in sorted((p for p in folder.rglob("*") if p.is_dir()), reverse=True):
                if not any(p.iterdir()):
                    p.rmdir()
    return stale
