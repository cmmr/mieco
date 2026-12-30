# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Actions from mieco's schema: what types a function's arguments and result have in QIIME 2, and a function that
converts them. A function whose arguments or result have no type there has no action (``left_out()`` says why)."""

import inspect
import logging
import re
import warnings

import biom
import pandas as pd
import qiime2
import skbio
from q2_types.distance_matrix import DistanceMatrix
from q2_types.feature_data import FeatureData
from q2_types.feature_table import Balance, Composition, FeatureTable, Frequency, Normalized, PercentileNormalized, RelativeFrequency
from q2_types.ordination import PCoAResults
from q2_types.sample_data import AlphaDiversity, SampleData
from q2_types.tree import NewickFormat, Phylogeny, Rooted
from qiime2.plugin import Bool, Choices, Citations, Float, Int, List, Metadata, Range, Str, Threads

import mieco
from mieco import _schema

from . import _convert, _report, _types

# Functions that only run another by its name: each method is an action itself.
BY_NAME = {"alpha_test", "batch_correct", "count_ord", "da_sensitivity", "da_test", "dist_ord", "dist_test", "feature_assoc", "replace_zeros"}
SKIP = {"margin", "pairs", "taxa_dm", "warn", "clust"}

# What the methods that were ported from QIIME 2's own plugins, or follow them, are there.
FOLLOWS = {
    "alpha_div_rarefied": "q2-boots' alpha (kmer or phylogenetic metrics aside), with its rules for averaging; the draws differ for the same seed",
    "beta_div_rarefied": "q2-boots' beta, with its rules for averaging; the draws differ for the same seed",
    "core_features": "q2-feature-table's core-features",
    "first_differences": "q2-longitudinal's first-differences",
    "first_distances": "q2-longitudinal's first-distances",
    "nmit": "q2-longitudinal's nmit",
    "volatility": "q2-longitudinal's volatility",
    "percentile_norm": "q2-perc-norm's percentile-normalize",
    "random_forest": "q2-sample-classifier's classify-samples and regress-samples, with scikit-learn's random forest",
}
# What QIIME 2 has too, by another implementation.
ALSO = {
    "alpha_div": "q2-diversity's alpha and alpha-phylogenetic",
    "beta_div": "q2-diversity's beta and beta-phylogenetic",
    "pcoa": "q2-diversity's pcoa",
    "rarefy": "q2-feature-table's rarefy, whose draws differ",
    "permanova": "q2-diversity's beta-group-significance and adonis",
    "anosim": "q2-diversity's beta-group-significance",
    "permdisp": "q2-diversity's beta-group-significance",
    "alpha_kruskal": "q2-diversity's alpha-group-significance",
    "alpha_cor": "q2-diversity's alpha-correlation",
    "bioenv": "q2-diversity's bioenv",
    "ancom": "q2-composition's ancom",
    "ancombc": "q2-composition's ancombc, which runs the R package ANCOMBC; this one follows scikit-bio's ancombc()",
    "ancombc2": "q2-composition's ancombc2, which runs the R package ANCOMBC; this one follows scikit-bio's ancombc2()",
    "umap": "q2-diversity's umap",
    "tsne": "q2-diversity's tsne",
}

# The table that a function gives.
TABLES = {
    "rarefy": Frequency, "filter_features": Frequency, "combat_seq": Frequency, "conqur": Frequency, "qmp_rarefy": Frequency,
    "normalize": Normalized, "qmp_scale": Normalized, "mmuphin": Normalized, "ilr": Balance, "philr": Balance,
    "percentile_norm": PercentileNormalized, "replace_zeros_mult": Composition, "replace_zeros_gbm": Composition,
    "replace_zeros_sq": Composition, "replace_zeros_bl": Composition, "replace_zeros_czm": Composition,
}  # fmt: skip


def python_name(name):
    return {"data": "metadata", "cpus": "threads"}.get(name, _schema.python_name(name))


def plain(text):
    text = re.sub(r",? or any of the objects listed under Input Types", "", text)
    for r, words in ((r"`data`", "the metadata"), (r"\bNULL\b", "nothing"), (r"\bTRUE\b", "true"), (r"\bFALSE\b", "false")):
        text = re.sub(r, words, text)
    return " ".join(text.replace("`", "").split())


def choices(a):
    return [c for c in a.get("choices", []) if c is not None]


def in_range(kind, a):
    lo, hi = a.get("min"), a.get("max")
    hi = None if hi == "Inf" else hi
    if kind is Int and lo is not None and lo <= -(2**31) + 1:
        lo = hi = None
    if lo is None and hi is None:
        return kind
    convert = int if kind is Int else float
    return kind % Range(
        None if lo is None else convert(lo), None if hi is None else convert(hi), inclusive_start=not a.get("exclusive_min"), inclusive_end=not a.get("exclusive_max")
    )


def parameter(name, a):
    """(the type in QIIME 2, the view), or None."""
    type, many = a["type"], a.get("max_n") != 1
    if name == "cpus":
        return Threads, int
    if type == "choice" and choices(a):
        auto = ["auto"] if a.get("default") == "auto" and "auto" not in choices(a) else []
        kind = Int % Range(min(choices(a)), max(choices(a)), inclusive_end=True) if isinstance(choices(a)[0], int) else Str % Choices(auto + [str(c) for c in choices(a)])
        return (List[kind], list) if many else (kind, int if kind is Int else str)
    if type in ("integer", "number"):
        kind = in_range(Int if type == "integer" else Float, a)
        if many:
            return List[kind], list
        said = ["auto"] if a.get("auto") or a.get("default") == "auto" else []
        said = list(dict.fromkeys([*said, *map(str, choices(a))]))
        if said:
            return kind | Str % Choices(said), object
        return kind, int if type == "integer" else float
    if type == "logical":
        return Bool, bool
    if type in ("samples", "model", "formula", "rank"):
        return Str, str
    if type == "string":
        return (List[Str], list) if many else (Str, str)
    if type in ("levels", "features"):
        return List[Str], list
    return None


INPUTS = {
    "dist": (DistanceMatrix, skbio.DistanceMatrix, "Distances between the samples."),
    "tree": (Phylogeny[Rooted], NewickFormat, "The phylogeny of the features, whose tips have their names."),
    "alpha": (SampleData[AlphaDiversity], pd.Series, "Alpha diversity, one value per sample."),
}


def output(fn, kinds):
    """(name, semantic type, view, converter, description), or None for a visualization."""
    kind = set(kinds)
    if "alpha" in kind:
        return "alpha_diversity", SampleData[AlphaDiversity], pd.Series, _convert.to_alpha, "One value per sample."
    if "dist" in kind:
        return "distance_matrix", DistanceMatrix, skbio.DistanceMatrix, _convert.to_distances, "The distances between the samples."
    if kinds == ["ord"]:
        return "ordination", PCoAResults, skbio.OrdinationResults, _convert.to_ordination, "The samples' coordinates."
    if fn in TABLES:
        return "output_table", FeatureTable[TABLES[fn]], biom.Table, _convert.to_table, "The new table."
    if "da" in kind:
        return "differentials", FeatureData[_types.MiecoDifferential], mieco.Result, lambda result: result, "The whole result: a row per feature and covariate or group, every column."
    return None


def arguments(fn):
    """The function's arguments by name, in order, whose "choices" are ids (keys of a registry)."""
    all = _schema.document()["arguments"]
    return {all[key]["name"]: all[key] for key in _schema.document()["functions"][fn]["params"]}


def between_features(fn):
    rows = _schema.document()["registries"]["feature_assocs"].values()
    return any(row.get("fn") == fn for row in rows)


class Action:
    """What a function of mieco's is as an action, or ``why`` it can't be one."""

    def __init__(self, fn):
        self.fn, self.why = fn, None
        specs = arguments(fn)
        kinds = _schema.kinds(fn)
        entry = _schema.document()["functions"][fn]
        self.inputs, self.parameters, self.names, self.required, self.default = {}, {}, {}, {}, {}
        self.input_descriptions, self.parameter_descriptions, self.views = {}, {}, {}
        needs_data = any(a.get("required") and a["type"] in ("samples", "model") for a in specs.values())
        tree = self.tree()
        self.output = output(fn, kinds)

        if fn in BY_NAME:
            self.why = "it runs another method by its name, and those are actions"
        elif not kinds or "table" in kinds and fn not in TABLES or "batch" in kinds and fn not in TABLES:
            self.why = "its result has no type in QIIME 2"
        elif "dist" in kinds and between_features(fn):
            self.why = "its distances are between features, which have no type in QIIME 2"
        elif specs.get("x", {}).get("type") == "dist":
            self.why = "it takes associations between features, which have no type in QIIME 2"
        elif "sets" in specs:
            self.why = "it takes sets of variables, which have no type in QIIME 2"
        if self.why:
            return

        for name, a in specs.items():
            own = python_name(name)
            required = bool(a.get("required")) or (name == "tree" and tree == "required") or (name == "data" and needs_data)
            if name in SKIP or name == "...":
                continue
            if a["type"] == "counts" or "counts" in (a.get("forms") or []) and a.get("required") and name == "x":
                if name not in ("counts", "x") or "table" in self.inputs:
                    continue
                most = Frequency if self.output and self.output[1] == FeatureTable[Frequency] or entry.get("count_values") == ["counts"] else Frequency | RelativeFrequency
                own = "table"
                self.inputs[own], self.views[own] = FeatureTable[most], biom.Table
                self.input_descriptions[own] = "The feature table."
            elif a["type"] in INPUTS and (required or name in ("tree", "dm")):
                self.inputs[own], self.views[own], self.input_descriptions[own] = INPUTS[a["type"]]
            elif a["type"] == "metadata":
                self.parameters[own], self.views[own] = Metadata, qiime2.Metadata
                self.parameter_descriptions[own] = "Metadata of the samples, whose columns the other parameters name."
            else:
                found = parameter(name, a)
                if found is None or a["type"] in INPUTS:
                    if required:
                        self.why = f"its argument `{name}` ({a['type']}) has no type in QIIME 2"
                        return
                    continue
                self.parameters[own], self.views[own] = found
                text = plain(a.get("desc", ""))
                text += "" if not a.get("auto") or plain(a["auto"]) in text else f" auto: {plain(a['auto'])}"
                self.parameter_descriptions[own] = text
            self.names[own], self.required[own] = name, required
            if not required:
                self.default[own] = self.default_of(own, a)
        if not self.inputs:
            self.why = "it takes nothing that has a type in QIIME 2"

    def tree(self):
        """Whether the function works on a tree: "required", or "metric" where one of its metrics does."""
        for name, rows in _schema.document()["registries"].items():
            for row in rows.values():
                if row.get("fn") == self.fn and (row.get("tree") or row.get("phylo")):
                    return "required"
        return "required" if self.fn in ("beta_nti", "icamp", "mntd_ses", "mpd_ses", "phylo_signal", "assembly_processes", "philr") else None

    def default_of(self, own, a):
        v = a.get("default")
        if own == "threads":
            return 1
        if a.get("default_expr") or v == "Inf" or (v == "auto" and self.views[own] is list):
            return None
        if isinstance(v, list) or (v is not None and self.views[own] is list):
            v = v if isinstance(v, list) else [v]
            if a["type"] == "choice":
                return [x if isinstance(x, int) else str(x) for x in v]
            return [int(x) if a["type"] == "integer" else float(x) for x in v]
        if a["type"] == "number" and isinstance(v, int) and not isinstance(v, bool):
            return float(v)
        if isinstance(v, str) and a["type"] in ("integer", "number") and v != "auto" and v not in choices(a):
            return None
        if a["type"] == "string" and v is not None:
            return str(v)
        return v

    # ------------------------------------------------ what is run

    def callable(self):
        """A function of the signature that QIIME 2 looks at."""

        def run(output_dir=None, **given):
            tree = given.get("tree")
            args, said = {}, []
            for own, value in given.items():
                if value is None or (own == "tree" and "table" in given):
                    continue
                if own in self.default and value == self.default[own] and own != "threads" if not isinstance(value, (pd.Series, pd.DataFrame, biom.Table, skbio.DistanceMatrix, qiime2.Metadata)) else False:
                    continue  # mieco tells a value that is given from a default
                view = self.views[own]
                if view is biom.Table:
                    value = _convert.study(value, tree)
                elif view is NewickFormat:
                    value = _convert.newick(value)
                elif view is skbio.DistanceMatrix:
                    value = _convert.distances(value)
                elif view is qiime2.Metadata:
                    value = _convert.metadata(value)
                args[self.names[own]] = value
            with warnings.catch_warnings(record=True) as found:
                warnings.simplefilter("always", mieco.MiecoWarning)
                with Notes(said):
                    result = mieco.call(self.fn, **args)
            said += [str(w.message) for w in found]
            for s in said:
                print(s)  # QIIME 2 shows it with --verbose, and keeps it for an error
            if self.output is None:
                return _report.write(output_dir, result, self.about(), said)
            return self.output[3](result)

        own = sorted(self.names, key=lambda n: (not self.required[n], n not in self.inputs))
        P = inspect.Parameter
        if self.output is None:
            first = [P("output_dir", P.POSITIONAL_OR_KEYWORD, annotation=str)]
        else:
            first = []
        listed = [P(n, P.POSITIONAL_OR_KEYWORD, annotation=self.views[n], **({} if self.required[n] else {"default": self.default[n]})) for n in own]

        def function(*args, **kwargs):
            bound = run.__signature__.bind(*args, **kwargs)
            bound.apply_defaults()
            return run(**bound.arguments)

        run.__signature__ = function.__signature__ = inspect.Signature(first + listed, return_annotation=None if self.output is None else self.output[2])
        function.__name__ = function.__qualname__ = self.fn
        function.__annotations__ = {p.name: p.annotation for p in first + listed} | {"return": None if self.output is None else self.output[2]}
        function.__doc__ = self.about()
        return function

    # ------------------------------------------------ what is said of it

    def title(self):
        return inspect.getdoc(getattr(mieco, self.fn)).split("\n", 1)[0].rstrip(".")

    def about(self):
        text = inspect.getdoc(getattr(mieco, self.fn)).split("\nParameters\n")[0].split("\n", 2)[-1]
        first = " ".join(text.strip().split("\n\n")[0].split()).replace("`", "")
        if self.fn in FOLLOWS:
            first += f" The same method as {FOLLOWS[self.fn]}, which it follows."
        if self.fn in ALSO:
            first += f" In QIIME 2, see also {ALSO[self.fn]}."
        return first

    def citations(self):
        """The method's, as the registry has them."""
        out = {}
        refs = _schema.document()["references"]
        for rows in _schema.document()["registries"].values():
            for row in rows.values():
                if row.get("fn") != self.fn:
                    continue
                for key in (row.get("citation") or "").split():
                    r = refs.get(key)
                    if r is not None and r["title"]:
                        fields = {"title": r["title"], "author": r["authors"], "year": str(r["year"]), "journal": r["source"], "doi": r["doi"]}
                        out[key] = {k: v for k, v in fields.items() if v}
        return out


class Notes(logging.Handler):
    """What mieco says that is no warning, such as the pseudocount that it chose."""

    def __init__(self, said):
        super().__init__(logging.INFO)
        self.said, self.log = said, logging.getLogger("mieco")

    def emit(self, record):
        self.said.append(record.getMessage())

    def __enter__(self):
        self.level_was = self.log.level
        self.log.setLevel(logging.INFO)
        self.log.addHandler(self)

    def __exit__(self, *_):
        self.log.removeHandler(self)
        self.log.setLevel(self.level_was)


def functions():
    """mieco's functions but its metrics, each of which alpha_div or beta_div runs."""
    registries = _schema.document()["registries"]
    metrics = {row["fn"] for name in ("metrics:alpha", "metrics:beta") for row in registries[name].values()}
    return [fn for fn in mieco.functions() if fn not in metrics]


def actions():
    return [a for a in map(Action, functions()) if a.why is None]


def left_out():
    return {a.fn: a.why for a in map(Action, functions()) if a.why is not None}


def register(plugin):
    from qiime2.plugin import CitationRecord

    _types.register(plugin)
    for a in actions():
        given = dict(
            inputs=a.inputs, parameters=a.parameters, input_descriptions=a.input_descriptions, parameter_descriptions=a.parameter_descriptions,
            name=a.title(), description=a.about(), citations=Citations({k: CitationRecord("article", v) for k, v in a.citations().items()}).values(),
        )  # fmt: skip
        given["citations"] = list(given["citations"])
        if a.output is None:
            plugin.visualizers.register_function(function=a.callable(), **given)
        else:
            name, type, _, _, text = a.output
            plugin.methods.register_function(function=a.callable(), outputs=[(name, type)], output_descriptions={name: text}, **given)
