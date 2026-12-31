# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""One small call of every native function on the example study, once for every binding.

The examples in the Python package's help are these calls, and so are the
tests of the Galaxy tools and of the nf-core modules. ``call(fn)`` gives the
arguments by name. A value is what the function takes, or one of

* ``COUNTS``, ``DATA``, ``TREE``: the study's table, metadata and tree
* ``Made(name)``: a result that the call takes; ``INPUTS`` says what makes it
* a dict: several tables by name, or sets of variables

What can be told from the schema is worked out here (counts, distances, a
tree where the method needs one); ``CALLS`` has the rest.
"""

from common import arguments, registry_row


class Of:
    def __init__(self, name):
        self.name = name


class Made(Of):
    """A result."""


COUNTS, DATA, TREE = Of("counts"), Of("data"), Of("tree")

# The results that calls take, and the calls that make them.
INPUTS = {
    "dm": ("bray", {}),
    "adiv": ("shannon", {}),
    "ord": ("pcoa", {"n_axes": 3}),
    "constrained": ("rda", {"groups": "diet", "norm": "hellinger"}),
    "ord2": ("pca", {"norm": "hellinger", "n_axes": 3}),
    "fit": ("ancombc2", {"formula": "~ visit + ph", "term": "visit"}),
    "da": ("linda", {"formula": "~ diet"}),
    "tests": ("alpha_kruskal", {"groups": "visit", "pairwise": True}),
    "assoc": ("assoc_spearman", {"norm": "clr"}),
    "assoc2": ("assoc_spearman", {"norm": "percent"}),
    "net": ("assoc_network", {"threshold": 0.4}),
    "families": ("count_rollup", {"feature_groups": "Family"}),
    "by_diet": ("alpha_kruskal", {"groups": "visit", "split": "diet"}),
    "net2": ("assoc_network", {"x": Made("assoc2"), "threshold": 0.4}),
    "model": ("random_forest", {"y": "diet", "n_trees": 20, "n_folds": 0}),
}

BLOCKS = {"genera": COUNTS, "families": Made("families")}
groups = {"groups": "diet"}
perms = {"permutations": 99}
batch = {"batch": "run", "formula": "~ diet"}
two = {"numerator": ["Bifidobacterium", "Faecalibacterium"], "denominator": ["Bacteroides", "Phocaeicola"]}
series = {"subjects": "subject", "states": "day"}

CALLS = {
    "alpha_table": {"x": Made("tests")},
    "da_table": {"x": Made("da")},
    "list_methods": {"wrapper": "da_test"},
    "list_references": {"keys": ["bray1957", "zhou2022b"]},
    "match_alpha_test": {"test": "Kruskal-Wallis"},
    "match_batch_correction": {"method": "ComBat-seq"},
    "match_count_ord": {"method": "PCA"},
    "match_da_test": {"test": "ANCOM-BC2"},
    "match_dist_ord": {"method": "Principal Coordinates Analysis"},
    "match_dist_test": {"test": "adonis2"},
    "match_feature_assoc": {"method": "SparCC"},
    "match_metric": {"metric": "otus"},
    "match_norm": {"norm": "TSS"},
    "match_zero_replacement": {"method": "Bayes-Laplace"},
    "methods_text": {"x": Made("ord")},
    "split_level": {"x": Made("by_diet"), "level": "control"},
    "alpha_clme": {"formula": "~ day + ph", "term": "day", "n_bootstraps": 100},
    "alpha_cor": {"groups": "ph"},
    "alpha_div": {"metric": "shannon"},
    "alpha_div_rarefied": {"metric": "shannon", "depth": 1000, "times": 5},
    "alpha_kruskal": {"groups": "visit"},
    "alpha_lm": {"formula": "~ diet * day + (1 | subject)", "term": "diet"},
    "alpha_power": {"x": Made("adiv"), "groups": "diet", "sizes": [10, 20], "n_draws": 50},
    "alpha_test": {"test": "alpha_wilcoxon", "groups": "diet"},
    "alpha_ttest": groups,
    "alpha_wilcoxon": groups,
    "alr": {"denominator": "Bacteroides"},
    "ancom": groups,
    "ancombc": {"formula": "~ diet + ph", "term": "diet"},
    "ancombc2": {"formula": "~ diet + ph", "term": "diet"},
    "ancombc_dunnett": {"n_bootstraps": 50},
    "ancombc_trend": {"n_bootstraps": 50},
    "anosim": groups | perms,
    "assembly_processes": {"counts": COUNTS, "tree": TREE, "n_draws": 19},
    "assoc_cohesion": {"n_draws": 19},
    "assoc_network": {"threshold": 0.4},
    "assoc_network_compare": {"x": Made("net"), "y": Made("net2")},
    "assoc_network_diff": {"x": Made("assoc"), "y": Made("assoc2")},
    "assoc_network_random": {"n_random": 10},
    "assoc_network_robustness": {"counts": COUNTS, "n_draws": 10},
    "assoc_pairs": {"threshold": 0.4},
    "assoc_rmt": {"thresholds": [0.3, 0.4, 0.5]},
    "backward_select": {"formula": "~ diet + day + ph + age", "data": DATA},
    "balance": two,
    "batch_correct": {"method": "mmuphin"} | batch,
    "beta_div": {"metric": "bray"},
    "beta_div_rarefied": {"metric": "bray", "depth": 1000, "times": 5},
    "beta_nti": {"tree": TREE, "n_draws": 19},
    "beta_partition_multi": {"n_sites": 10, "n_draws": 20},
    "bioenv": {"data": DATA, "formula": "~ ph + day + age"},
    "capda": groups | perms,
    "capscale": {"formula": "~ diet + ph", "data": DATA},
    "cca": {"formula": "~ diet + ph"} | perms,
    "coda_lasso": {"y": "diet", "n_folds": 3},
    "coda_lasso_pairwise": {"y": "diet", "n_folds": 3},
    "coinertia": {"x": COUNTS, "y": ["ph", "age", "day"]} | perms,
    "combat": {"norm": "clr"} | batch,
    "combat_seq": batch,
    "composition_power": {"counts": COUNTS} | groups | {"sizes": [5, 10], "n_draws": 50},
    "conqur": {"taus": [0.25, 0.5, 0.75]} | batch,
    "conqur_tune": {"taus": [0.25, 0.5, 0.75], "prevalence": [0, 1], "quantile_type": "standard"} | batch,
    "corncob": {"formula": "~ diet + ph"},
    "count_ord": {"method": "pca"},
    "count_rollup": {"feature_groups": "Phylum"},
    "cross_assoc": {"x": COUNTS, "y": ["ph", "age", "day"], "norm": "clr"},
    "ctf": series,
    "da_lm": {"formula": "~ diet + (1 | subject)", "term": "diet"},
    "da_sensitivity": {"test": "da_ttest"} | groups | {"pseudocount": [0.1, 0.5, 1]},
    "da_test": {"test": "linda", "groups": "diet"},
    "da_ttest": groups,
    "da_wilcoxon": groups,
    "dbmem": {"space": ["ph", "age"], "data": DATA},
    "dbrda": {"formula": "~ diet + ph", "data": DATA},
    "decontam": {"conc": "dna"},
    "decontam_not": {"neg": "blank"},
    "deseq2": groups,
    "deseq2_lrt": {"formula": "~ diet + run", "reduced": "~ run"},
    "diablo": {"counts": BLOCKS} | groups | {"n_features": 5},
    "diablo_tune": {"counts": BLOCKS} | groups | {"n_features": [3, 6], "n_axes": 1, "n_folds": 3, "n_repeats": 1},
    "dirmult_lm": {"formula": "~ diet + ph", "n_draws": 16},
    "dirmult_ttest": groups | {"n_draws": 16},
    "dist_ord": {"method": "nmds"},
    "dist_test": {"test": "permanova", "groups": "diet"},
    "distance_decay": {"space": ["ph", "age"], "n_draws": 19} | perms,
    "dysbiosis_score": groups | {"control": "control"},
    "edger": groups,
    "edger_exact": groups,
    "edger_lrt": groups,
    "elastic_net": {"y": "diet", "n_folds": 3},
    "enterotype": {"x": COUNTS, "n_types": [2, 3]},
    "envfit": {"data": DATA, "formula": "~ ph + diet"} | perms,
    "fastancom": {"formula": "~ diet + ph", "term": "diet"},
    "feast": {"sources": "source"},
    "feature_assoc": {"method": "rho_p"},
    "feature_volatility": series | {"n_trees": 20, "n_bootstraps": 20},
    "filter_features": {"detection": 5, "prevalence": 0.1},
    "first_differences": series,
    "first_distances": series | {"baseline": 0},
    "forward_select": {"x": COUNTS, "data": DATA, "formula": "~ diet + ph + age", "norm": "hellinger"} | perms,
    "halla": {"x": COUNTS, "y": ["ph", "age", "day"]},
    "hill": {"q": 1},
    "icamp": {"tree": TREE, "n_draws": 19},
    "indicator_species": groups | perms,
    "largevis": {"n_epochs": 50},
    "lda": groups,
    "lefse": groups | {"n_bootstraps": 10},
    "limma": groups,
    "limma_voom": groups,
    "linda": {"formula": "~ diet + (1 | subject)"},
    "log_ratio": two,
    "log_ratio_features": {"x": Made("da")},
    "maaslin2": {"formula": "~ diet + ph"},
    "maaslin3": {"formula": "~ diet + ph"},
    "mantel": {"y": "ph"} | perms,
    "mantel_correlogram": {"y": "ph"} | perms,
    "mantel_partial": {"y": "ph", "given": "age"} | perms,
    "mantel_regression": {"formula": "~ ph + age", "data": DATA} | perms,
    "mds": {"n_starts": 2},
    "metagenomeseq": groups,
    "metagenomeseq_zig": groups,
    "mirkat": groups,
    "mmuphin": batch,
    "mntd_ses": {"tree": TREE, "n_draws": 99},
    "mpd_ses": {"tree": TREE, "n_draws": 99},
    "moran_i": {"x": "dna", "space": ["ph", "age"]} | perms,
    "mrpp": groups | perms,
    "niche_breadth": {"groups": "site"},
    "niche_breadth_test": {"groups": "site", "n_draws": 19},
    "nmds": {"n_starts": 5},
    "nmit": {"subjects": "subject"},
    "nodf_test": {"n_draws": 19},
    "normalize": {"norm": "clr"},
    "oplsda": groups,
    "ord_biplot": {"ord": Made("ord"), "counts": COUNTS},
    "pairwise_letters": {"x": Made("tests")},
    "pca": {"norm": "hellinger"},
    "plot_abundance": groups | {"n_features": 12},
    "plot_composition": groups | {"feature_groups": "Family", "n_feature_groups": 6},
    "plot_frequency": {"features": ["Bacteroides", "Blautia"], "conc": "dna"},
    "plot_ternary": {"parts": ["Bacteroides", "Faecalibacterium", "Blautia"]} | groups,
    "percentile_norm": {"batch": "run", "groups": "diet", "control": "control", "min_controls": 5},
    "permanova": {"formula": "~ diet * day", "by": "terms"},
    "permanova_power": groups | {"sizes": [5, 10], "n_draws": 20} | perms,
    "permdisp": groups | perms,
    "philr": {"tree": TREE},
    "phylo_signal": {"tree": TREE, "data": DATA, "formula": "~ ph + age", "n_classes": 10} | perms,
    "plsda": groups,
    "principal_response_curves": {"treatment": "diet", "time": "visit", "norm": "hellinger"} | perms,
    "procrustes": {"ord": Made("ord"), "target": Made("ord2")},
    "procrustes_test": {"ord": Made("ord"), "target": Made("ord2")} | perms,
    "prune_tree": {"tree": TREE, "tips": ["Bacteroides", "Prevotella", "Blautia", "Roseburia"]},
    "qmp_rarefy": {"load": "load"},
    "qmp_scale": {"load": "load"},
    "rademu": groups,
    "random_forest": {"y": "diet", "n_trees": 50, "n_folds": 3},
    "rarefy": {"depth": 1000},
    "raup_crick_null": {"n_draws": 19},
    "rda": {"formula": "~ diet + ph", "norm": "hellinger"},
    "read_tree": {"newick": "((a:1,b:2):0.5,c:3);"},
    "replace_zeros": {"method": "mult"},
    "root_midpoint": {"tree": TREE},
    "shared_features": groups,
    "simper": groups | perms,
    "size_factors": {"norm": "tmm"},
    "rpca_joint": {"counts": BLOCKS, "n_test_samples": 6},
    "sourcetracker": {"sources": "source", "depth": 100, "n_restarts": 2, "n_burnin": 10},
    "sparcc": {"n_draws": 5},
    "splsda": groups | {"n_features": 5},
    "splsda_tune": groups | {"n_features": [3, 6], "n_axes": 2, "n_folds": 3, "n_repeats": 1},
    "stochasticity_ratio": {"n_draws": 19},
    "structural_zeros": groups,
    "subject_summary": series | {"measure": "slope"},
    "titan": {"gradient": "ph", "n_bootstraps": 5} | perms,
    "tsne": {"perplexity": 8},
    "umap": {"n_neighbors": 8},
    "varpart": {"x": COUNTS, "sets": {"design": "~ diet + day", "chemistry": "~ ph"}, "norm": "hellinger"},
    "varpart_hierarchical": {"x": COUNTS, "sets": {"diet": "diet", "ph": "ph", "age": "age"}, "norm": "hellinger"},
    "vif": {"ord": Made("constrained")},
    "volatility": series | {"n_bootstraps": 20},
}

# Functions that have no example: what they need, the study hasn't.
NONE = {
    "geo_dist": "Its sites have longitudes and latitudes, and the study's samples have none.",
    "valencia": "Its types are of vaginal communities, and the study's samples are not.",
}


def call(fn):
    """The arguments of the example of ``fn``, in the order of its own; None where there is none."""
    if fn in NONE:
        return None
    specs, given = arguments(fn), dict(CALLS.get(fn, {}))
    for name, a in specs.items():
        if name in given or not (a.get("required") or name == "tree"):
            continue
        if name == "counts":
            given[name] = COUNTS
        elif a["type"] == "tree":
            row = registry_row(fn)[1]
            if a.get("required") or (row and row.get("tree")):
                given[name] = TREE
        elif name in ("dm", "ord", "fit", "net", "model"):
            given[name] = Made(name)
        elif a["type"] == "alpha":
            given[name] = Made("adiv")
        elif name == "x" and fn.startswith("assoc_"):
            given[name] = Made("assoc")
        elif name == "x":
            given[name] = Made("adiv")
    missing = [n for n, a in specs.items() if a.get("required") and n not in given and n != "..."]
    if missing:
        raise SystemExit(f"data-raw/bindings/calls.py: the call of {fn} needs {', '.join(missing)}: a row of CALLS.")
    # A column that is named is of the metadata.
    if "data" in specs and "data" not in given and any(names_columns(specs.get(n, {}), v) for n, v in given.items()):
        given["data"] = DATA
    return {name: given[name] for name in [*specs, *given] if name in given}


def names_columns(spec, value):
    if isinstance(value, dict):
        return spec.get("type") == "column_sets"  # and not tables
    return isinstance(value, (str, list)) and spec.get("type") in ("samples", "columns", "model", "formula", "metadata")


def made(name):
    """What makes a result that a call takes: (function, its arguments)."""
    fn, given = INPUTS[name]
    was = CALLS.get(fn)
    try:
        CALLS[fn] = given
        return fn, call(fn)
    finally:
        if was is None:
            del CALLS[fn]
        else:
            CALLS[fn] = was
