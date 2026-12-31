# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Writes nf-core modules, one a command of the C program, from the schema.

    python data-raw/bindings/nfcore_modules.py [--check]              # all of them, in nf-core/
    python data-raw/bindings/nfcore_modules.py --out <folder> [--all | <function> ...]

nf-core/ has the layout of nf-core/modules. A pull request there takes what
``--out`` writes of a few modules, with their snapshots, once bioconda has the
package: plans/packaging.md, "nf-core". The snapshots
(``tests/main.nf.test.snap``) are nf-test's own, and are left as they are.
"""

import argparse
import re
import textwrap
from pathlib import Path

import calls
import common
from common import Text, entry, kinds, native, pages, title
from galaxy_tools import ABOUT, BY_NAME, draws, is_tree, other_forms, plain, with_places
from test_inputs import one as file_name
from test_inputs import word_list

FOLDER = "nf-core"
# The build of bioconda's package, which names the container: known once it is there.
BUILD = "py312h577a1d6_0"

FILES = {
    "counts": ("*.{tsv,biom,moxi}", "Table of counts: tab-separated text with samples in columns, a BIOM table (JSON) or a moxi file"),
    "metadata": ("*.{tsv,moxi}", "Metadata, a row per sample: tab-separated text, or a moxi file that has it"),
    "dist": ("*.{moxi,tsv}", "Distances: a moxi file of another mieco module, or a table"),
    "tree": ("*.{nwk,newick,tree,moxi}", "Tree of the features, in Newick format"),
    "result": ("*.moxi", "Result of another mieco module"),
    "ordination": ("*.{moxi,tsv}", "Ordination: a moxi file of another mieco module, or a table"),
    "alpha": ("*.{moxi,tsv}", "Alpha diversity: a moxi file of another mieco module, or a table"),
    "table": ("*.tsv", "Table"),
}
FIGURES = ("svg", "pdf", "png")  # The formats of a figure: the one that ext.args names.
# Of a function that draws a table (plot_composition()) the figure is the main output, always there: the format
# that ext.args names, as the program reads it, or SVG.
SUFFIX = """\
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    suffix = args.find(/(?i)--plot\\.format[\\s=]+['"]?(svg|pdf|png)/) { found -> found[1].toLowerCase() } ?: 'svg'"""
SKIP = {"pairs", "margin", "cpus", "taxa_dm", "centroids", "patterns", "assoc_args", "network_args", "permutations"}


def arguments(fn):
    return with_places(common.arguments(fn))


def module_name(fn):
    """nf-core's names have no punctuation: alphadiv."""
    return fn.replace("_", "")


def in_files(fn):
    """The arguments that are files, as the module's inputs: [(name, schema's argument, type)]."""
    out = []
    for name, a in arguments(fn).items():
        if name in SKIP:
            continue
        type = a["type"]
        if type in ("object", "list") and a.get("required"):
            type = next((f for f in a.get("forms", ["counts"]) if f in FILES), "counts")
        if type in FILES:  # (Those that can be left out too: a file that is no input isn't there when the process runs.)
            out.append((name, a, type))
        elif other_forms(a) and a.get("required"):
            out.append((name, a, "table"))
    # (A command takes a table of its own for these, or names of columns.)
    return sorted(out, key=lambda x: not x[1].get("required"))


def values(fn):
    """The required arguments that are no files: inputs of the kind `val`."""
    files = {n for n, _, _ in in_files(fn)}
    return [(n, a) for n, a in arguments(fn).items() if a.get("required") and n not in files and n not in SKIP and n != "..."]


def several(a):
    """Whether a value can be a list: names of features, of tips."""
    return a["type"] in ("features", "string", "columns") and a.get("max_n") != 1


def at_sign(fn, name):
    return "@" if arguments(fn)[name]["type"] in ("samples", "columns") else ""


def command(fn):
    """The process's variables, and the lines of its command."""
    lets, lines = [], []
    for name, a, _ in in_files(fn):
        if fn == "predict" and name == "counts":  # A table; of a model of diablo(), one for each block, by its file's name.
            lets.append("    def counts_arg = [counts].flatten().size() > 1 ? [counts].flatten().collect { it -> \"${it.baseName}=${it}\" }.join(' ') : \"${counts}\"")
            lines.append("--counts ${counts_arg}")
        elif a["type"] == "list":
            lets.append(f'    def {name}_arg = [{name}].flatten().collect {{ it -> "${{it.baseName}}=${{it}}" }}.join(\' \')')
            lines.append(f"--{name} ${{{name}_arg}}")
        elif a.get("required") and not other_forms(a):
            lines.append(f"--{name} {at_sign(fn, name)}${{{name}}}")
        else:
            lets.append(f"    def {name}_arg = {name} ? \"--{name} {at_sign(fn, name)}${{{name}}}\" : ''")
            lines.append(f"${{{name}_arg}}")
    for name, a in values(fn):
        if several(a):
            lets.append(f"    def {name}_arg = [{name}].flatten().collect {{ it -> \"'${{it}}'\" }}.join(' ')")
        lines.append(f"--{name} ${{{name}_arg}}" if several(a) else f"--{name} '${{{name}}}'")
    return lets, lines


def main_nf(fn):
    lets, lines = command(fn)
    v = common.version()
    inputs = []
    for n, (name, _, _) in enumerate(in_files(fn), 1):
        inputs.append(f"    tuple val(meta{n if n > 1 else ''}), path({name})")
    inputs += [f"    val {name}" for name, _ in values(fn)]
    out = "nwk" if is_tree(fn) else "tsv"
    drawn = common.draws(fn)
    outputs = ['    tuple val(meta), path("${prefix}.${suffix}"), emit: figure'] if drawn else []
    outputs += [f'    tuple val(meta), path("${{prefix}}.{out}"), emit: {out}']
    if not is_tree(fn):
        outputs += ['    tuple val(meta), path("${prefix}.moxi"), emit: moxi']
    if not is_tree(fn) and not drawn:
        outputs += ['    tuple val(meta), path("${prefix}.*.tsv"), emit: parts, optional: true']
    if draws(fn):
        outputs += [f'    tuple val(meta), path("*.{f}"), emit: {f}, optional: true' for f in FIGURES]
    outputs += ['    tuple val("${task.process}"), val(\'mieco\'), eval("mieco --version | sed \'s/^mieco //\'"), topic: versions, emit: versions_mieco']
    body = [f"mieco {fn}", *lines, "$args", "--cpus $task.cpus", *(["--plot ${prefix}.${suffix}"] if drawn else []), f"--out ${{prefix}}.{out}", *([] if is_tree(fn) else ["--result ${prefix}.moxi"])]
    same = [n for n, _, t in in_files(fn)]
    guard = [
        f"    if ([{', '.join(same)}].flatten().any {{ it -> \"${{it}}\" in {names} }}) {{ error(\"Input and output names are the same, set prefix in module configuration to disambiguate!\") }}"
        for names in (['["${prefix}.tsv", "${prefix}.moxi"]'] if not is_tree(fn) else ['["${prefix}.nwk"]'])
    ]  # fmt: skip
    files = [*(["touch ${prefix}.${suffix}"] if drawn else []), f"touch ${{prefix}}.{out}", *([] if is_tree(fn) else ["touch ${prefix}.moxi"])]
    label = "process_medium" if any(a in arguments(fn) for a in ("permutations", "n_draws", "n_bootstraps", "n_trees")) else "process_low"
    before = SUFFIX if drawn else """\
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}\""""
    stub = SUFFIX if drawn else """\
    prefix = task.ext.prefix ?: "${meta.id}\""""
    return f"""\
process MIECO_{module_name(fn).upper()} {{
    tag "$meta.id"
    label '{label}'

    conda "${{moduleDir}}/environment.yml"
    container "${{ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mieco:{v}--{BUILD}' :
        'quay.io/biocontainers/mieco:{v}--{BUILD}' }}"

    input:
{chr(10).join(inputs)}

    output:
{chr(10).join(outputs)}

    when:
    task.ext.when == null || task.ext.when

    script:
{before}
{chr(10).join(lets + guard)}
    \"\"\"
    {(' ' + chr(92) * 2 + chr(10) + '        ').join(body)}
    \"\"\"

    stub:
{stub}
    \"\"\"
    {(chr(10) + '    ').join(files)}
    \"\"\"
}}
"""


class Yaml(Text):
    def code(self, s):
        return s


def block(text, pad, bullet=""):
    """A text of several words, folded; the item of a list, after its ``bullet``."""
    lines = textwrap.wrap(
        " ".join(text.split()), 110 - pad, initial_indent=bullet, subsequent_indent=" " * len(bullet), break_long_words=False, break_on_hyphens=False
    )
    return "|\n" + "\n".join(" " * pad + line for line in lines)


def meta_entry(n, pad, dash="- "):
    s = " " * pad
    return f"{s}{dash}meta{n if n > 1 else ''}:\n{s}    type: map\n{s}    description: |\n{s}      Groovy Map containing sample information\n{s}      e.g. `[ id:'test' ]`\n".replace(
        f"\n{s}    ", f"\n{s}{' ' * len(dash)}  "
    )


def meta_yml(fn):
    page = pages().get(fn, {})
    about, *more = common.description(fn, Yaml()).split("\n\n")
    more = "".join("\n" + block(item, 2, "- ")[2:] for item in more[0][2:].split("\n- ")) if about.endswith(":") and more else ""  # The list it announces.
    words = [w for w in ("microbiome", "statistics", common.headings()[common.group(fn)].lower(), fn.replace("_", " "))]
    out = f"""\
# yaml-language-server: $schema=https://raw.githubusercontent.com/nf-core/modules/master/modules/meta-schema.json
name: "mieco_{module_name(fn)}"
description: {block(f"{title(fn)}. {about}", 2)}{more}
keywords:
{chr(10).join(f"  - {w}" for w in dict.fromkeys(words))}
tools:
  - "mieco":
      description: "Microbial ecology statistics, computed in parallel C"
      homepage: "https://cmmr.github.io/mieco/"
      documentation: "https://cmmr.github.io/mieco/reference/{page.get('file', fn)}.html"
      tool_dev_url: "https://github.com/cmmr/mieco"
      doi: ""
      licence: ["MIT"]
      identifier: ""
input:
"""
    for n, (name, a, type) in enumerate(in_files(fn), 1):
        pattern, what = FILES[type]
        said = plain(a.get("desc", ""))
        what = f"{what}. {said}" if name not in ("counts", "data", "tree", "dm") else what + "."
        if fn == "predict":
            what = {
                "counts": f"{what} {said} For a model of diablo(), a table for each block, in files of the blocks' names",
                "data": f"{what} {said}",
            }.get(name, what) + ("" if name == "data" else ".")
            what = what.replace("..", ".")
        if not a.get("required"):
            what = what.rstrip() + " Optional: [] for none."
        elif other_forms(a):
            what = what.rstrip() + f" Or [], and the names of columns of the metadata in ext.args: --{name} <column> ..."
        out += f"""\
  - - meta{n if n > 1 else ''}:
        type: map
        description: |
          Groovy Map containing sample information
          e.g. `[ id:'test' ]`
    - {name}:
        type: file
        description: {block(what, 10)}
        pattern: "{pattern}"
        ontologies: []
"""
    for name, a in values(fn):
        out += f"""\
  - {name}:
      type: {"list" if several(a) else "string"}
      description: {block(plain(a.get("desc", "")) + (" One, or a list." if several(a) else ""), 8)}
"""
    out += "output:\n"
    kind = "nwk" if is_tree(fn) else "tsv"
    outs = [(kind, f"${{prefix}}.{kind}", f"*.{kind}", "Tree, in Newick format" if is_tree(fn) else "The result's table")]
    if common.draws(fn):
        figure = "The figure: SVG, or PDF or PNG where ext.args asks for it: --plot.format pdf, or --plot.format png --plot.dpi 300. Its size is --plot.width and --plot.height, in inches"
        outs = [("figure", "${prefix}.${suffix}", "*.{svg,pdf,png}", figure), (kind, f"${{prefix}}.{kind}", f"*.{kind}", "The table of what is drawn")]
    if not is_tree(fn):
        outs += [("moxi", "${prefix}.moxi", "*.moxi", "The whole result, for other mieco modules, R (mieco) and Python (mieco.read_result())")]
    if not is_tree(fn) and not common.draws(fn):
        outs += [
            ("parts", "${prefix}.*.tsv", "*.*.tsv", "Other tables of the result, where ext.args asks for them: --part " + f"{(entry(fn)['returns'].get('parts') or ['name'])[-1]} <prefix>.<name>.tsv"),
        ]  # fmt: skip
    if draws(fn):
        outs += [(f, f"*.{f}", f"*.{f}", f"Figure, where ext.args asks for it as {f.upper()}: --plot <prefix>.{f} --plot.groups <column>") for f in FIGURES]
    for emit, path, pattern, what in outs:
        out += f"""\
  {emit}:
    - - meta:
          type: map
          description: |
            Groovy Map containing sample information
            e.g. `[ id:'test' ]`
      - "{path}":
          type: file
          description: {block(what, 12)}
          pattern: "{pattern}"
          ontologies: []
"""
    version = """\
    - - "${task.process}":
          type: string
          description: The name of the process
      - "mieco":
          type: string
          description: The name of the tool
      - "mieco --version | sed 's/^mieco //'":
          type: eval
          description: The expression to obtain the version of the tool
"""
    return out + "  versions_mieco:\n" + version + "topics:\n  versions:\n" + version + 'authors:\n  - "@dansmith01"\nmaintainers:\n  - "@dansmith01"\n'


def environment(fn):
    return f"""\
---
# yaml-language-server: $schema=https://raw.githubusercontent.com/nf-core/modules/master/modules/environment-schema.json
channels:
  - conda-forge
  - bioconda
dependencies:
  - "bioconda::mieco={common.version()}"
"""


def nf_test(fn):
    given = dict(calls.call(fn))
    files, vals = in_files(fn), values(fn)

    def one(v):
        return f"file(params.modules_testdata_base_path + 'mieco/{file_name(v)}', checkIfExists: true)"

    lines = []
    for k, (name, a, _) in enumerate(files):
        v = given.pop(name, None)
        if isinstance(v, dict):
            text = "[" + ", ".join(one(x) for x in v.values()) + "]"
        elif name == "counts" and "feature_groups" in given:   # (A rank, of a table that has its taxonomy.)
            text = "file(params.modules_testdata_base_path + 'mieco/study.biom', checkIfExists: true)"
        elif isinstance(v, calls.Of):
            text = one(v)
        else:
            text = "[]"
            if v is not None:
                given[name] = v
        lines += [f"input[{k}] = [", f"    [ id:'{'test' if k == 0 else 'study'}' ],", f"    {text}", "]"]
    for k, (name, _) in enumerate(vals, len(files)):
        v = given.pop(name)
        lines.append(f"input[{k}] = '{v}'" if not isinstance(v, list) else f"input[{k}] = [{', '.join(repr(str(x)) for x in v)}]")
    if common.draws(fn) and "feature_groups" in given:  # (word_list() has a table's column in place of the rank.)
        more = ["--feature_groups", given.pop("feature_groups")]
    else:
        more = []
    more += [w if re.fullmatch(r"[\w.=-]+", w) else f"'{w}'" for w in word_list(fn, given)[1:]]
    inputs = "\n".join(" " * 16 + line for line in lines)
    check = (
        "{ assert snapshot(process.out.nwk, process.out.findAll { key, val -> key.startsWith('versions') }).match() }"
        if is_tree(fn)
        else """{ assert path(process.out.tsv[0][1]).readLines().size() > 1 },
                { assert file(process.out.moxi[0][1]).size() > 200 },
                { assert snapshot(
                    path(process.out.tsv[0][1]).readLines()[0],
                    file(process.out.moxi[0][1]).name,
                    process.out.findAll { key, val -> key.startsWith('versions') }
                ).match() }"""
    )
    config = f"""\
process {{
    withName: 'MIECO_{module_name(fn).upper()}' {{
        ext.args = params.module_args
    }}
}}
"""
    if not common.draws(fn):
        cases = [("", more, check, ""), (" - stub", [], STUB, "-stub")]
    else:  # A test for each format.
        figure = "path(process.out.figure[0][1])"
        named = """,
                { assert snapshot(
                    file(process.out.figure[0][1]).name,
                    process.out.findAll { key, val -> key.startsWith('versions') }
                ).match() }"""
        cases = [
            ("", more, f"{{ assert {figure}.text.contains('Blautia') }},\n{' ' * 16}{check}", ""),
            (" - pdf", [*more, "--plot.format", "pdf"], f"{{ assert {figure}.bytes[0..3] == '%PDF'.bytes.toList() }}{named}", ""),
            (" - png", [*more, "--plot.format", "png", "--plot.dpi", "72"], f"{{ assert javax.imageio.ImageIO.read({figure}.toFile()).width == 504 }}{named}", ""),
            (" - stub", [], STUB, "-stub"),
        ]  # fmt: skip
    tests = "\n".join(one_test(f"{fn} of a study{name}", options, " ".join(words), inputs, asserts) for name, words, asserts, options in cases)
    test = f"""\
nextflow_process {{

    name "Test Process MIECO_{module_name(fn).upper()}"
    script "../main.nf"
    process "MIECO_{module_name(fn).upper()}"
    config "./nextflow.config"

    tag "modules"
    tag "modules_nfcore"
    tag "mieco"
    tag "mieco/{module_name(fn)}"

{tests}
}}
"""
    return test, config


STUB = "{ assert snapshot(sanitizeOutput(process.out)).match() }"


def one_test(name, options, args, inputs, check):
    first = f'\n        options "{options}"\n' if options else ""
    return f"""\
    test("{name}") {{
{first}
        when {{
            params {{
                module_args = "{args}"
            }}
            process {{
                \"\"\"
{inputs}
                \"\"\"
            }}
        }}

        then {{
            assert process.success
            assertAll(
                {check}
            )
        }}

    }}
"""


def module(fn):
    """{path: content} of a module, and of the files that its test reads (which go to nf-core/test-datasets)."""
    base = f"modules/nf-core/mieco/{module_name(fn)}"
    test, config = nf_test(fn)
    data = {f"test-data/mieco/{name}": (common.ROOT / "galaxy/test-data" / name).read_bytes() for name in re.findall(r"'mieco/([^']+)'", test)}
    return data | {
        f"{base}/main.nf": main_nf(fn),
        f"{base}/meta.yml": meta_yml(fn),
        f"{base}/environment.yml": environment(fn),
        f"{base}/tests/main.nf.test": test,
        f"{base}/tests/nextflow.config": config,
    }


# The rest of the layout of nf-core/modules that running a module's tests here takes.
AROUND = {
    ".nf-core.yml": "repository_type: modules\norg_path: nf-core\n",
    "nf-test.config": """\
// Runs the modules' tests here, as nf-core/modules' own nf-test.config does there.
config {
    testsDir "."
    workDir System.getenv("NFT_WORKDIR") ?: ".nf-test"
    configFile "tests/config/nf-test.config"
    profile ""
    plugins {
        load "nft-utils@2.0.0"
    }
}
""",
    "tests/config/nf-test.config": """\
params {
    // In nf-core/modules, the test-datasets repository's; here this repository's study.
    modules_testdata_base_path = System.getenv('NXF_MODULES_TESTDATA_BASE') ?: "${projectDir}/test-data/"
    module_args                = ''
}

process {
    cpus   = 2
    memory = '3.GB'
    time   = '1.h'
}

profiles {
    conda       { conda.enabled       = true }
    micromamba  { conda.enabled       = true; conda.useMicromamba = true }
    docker      { docker.enabled      = true; docker.runOptions = '-u $(id -u):$(id -g)' }
    singularity { singularity.enabled = true; singularity.autoMounts = true }
}
""",
}


def functions():
    metrics = {m for m in native() if (common.registry_row(m)[0] or "").startswith("metrics:")}
    return sorted([fn for fn in native() if fn not in metrics | BY_NAME | ABOUT and fn not in calls.NONE] + ["predict"])


def files():
    out = {f"{FOLDER}/{path}": text for path, text in AROUND.items()}
    for fn in functions():
        out |= {f"{FOLDER}/{path}": text for path, text in module(fn).items()}
    return out


def snapshots():
    """nf-test's record of each module's test, which is made by running it."""
    return tuple(f"{FOLDER}/modules/nf-core/mieco/{module_name(fn)}/tests/main.nf.test.snap" for fn in functions())


def main():
    args = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    args.add_argument("--check", action="store_true")
    args.add_argument("--out", type=Path)
    args.add_argument("--all", action="store_true")
    args.add_argument("fn", nargs="*")
    args = args.parse_args()
    if args.out:
        for path, text in AROUND.items():
            (args.out / path).parent.mkdir(parents=True, exist_ok=True)
            (args.out / path).write_text(text, encoding="utf-8")
        for fn in functions() if args.all or not args.fn else args.fn:
            if fn not in functions():
                raise SystemExit(f"{fn}: a metric is run by alpha_div or beta_div, a method by its own name; the modules: {', '.join(functions())}.")
            for path, text in module(fn).items():
                (args.out / path).parent.mkdir(parents=True, exist_ok=True)
                (args.out / path).write_bytes(text if isinstance(text, bytes) else text.encode("utf-8"))
            snap = f"modules/nf-core/mieco/{module_name(fn)}/tests/main.nf.test.snap"
            if (common.ROOT / FOLDER / snap).exists():
                (args.out / snap).write_bytes((common.ROOT / FOLDER / snap).read_bytes())
        return
    stale = common.write_all(files(), FOLDER, args.check, keep=(*snapshots(), f"{FOLDER}/.nf-test", f"{FOLDER}/.nextflow"))
    if args.check and stale:
        raise SystemExit("Not as data-raw/bindings/nfcore_modules.py writes them: " + ", ".join(stale) + ". Run it.")


if __name__ == "__main__":
    main()
