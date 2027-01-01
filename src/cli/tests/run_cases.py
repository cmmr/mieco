#!/usr/bin/env python3
# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
"""The command-line program in C against what mieco's program on R gives for
the same commands (cases.json, which data-raw/cli_cases.r writes), and on
files that no program should be able to trip over. Python's standard library
alone; run by CTest:  python3 run_cases.py <the program>

With MIECO_SAME_BITS=1 (on the machine where the cases were made) the bytes
must be the same. Elsewhere the C library's exp()
and log() may differ in the last bit, so numbers may differ by 1e-12 of
themselves there, and with --close (a program run by an emulator); by 1e-8 in the
cases marked "close", many of whose fits stop at a tolerance of their own."""

import base64
import gzip
import hashlib
import json
import os
import platform
import re
import subprocess
import sys
import tempfile

PROGRAM = os.path.abspath(sys.argv[1])
HERE = os.path.dirname(os.path.abspath(__file__))
sys.dont_write_bytecode = True  # (Nothing is left beside the sources.)
sys.path.insert(0, HERE)
import figures  # noqa: E402
# (Not on every Linux on x86-64: the C library chooses its exp() and log() by
# the processor, and those differ in the last bit. MIECO_SAME_BITS=1 says that
# this is the machine the cases were made on.)
EXACT = "--close" not in sys.argv and os.environ.get("MIECO_SAME_BITS") == "1"
NUMBER = re.compile(r"(?<![\w.])[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?(?![\w.])")

failed = 0
n_checks = 0


def check(ok, what, *more):
    global failed, n_checks
    n_checks += 1
    if ok:
        return
    failed += 1
    if failed <= 20:
        print("FAILED:", what)
        for m in more:
            print("   ", str(m)[:1500])


def same_lines(got, want, most=1e-12):
    if got == want:
        return True
    if EXACT or len(got) != len(want):
        return False
    for g, w in zip(got, want):
        if NUMBER.sub("#", g) != NUMBER.sub("#", w):
            return False
        for a, b in zip(NUMBER.findall(g), NUMBER.findall(w)):
            if a != b and abs(float(a) - float(b)) > most * max(abs(float(a)), abs(float(b)), 1e-3):
                return False
    return True


# (What files say of the run that wrote them, CLI_TOLD of tests/full/cli_c.r: when, with what and for
# how long. Every run has others, and the cases have the files' MD5.)
ENV = dict(os.environ, SOURCE_DATE_EPOCH="1700000000", MIECO_STEP_ENVIRONMENT='{"made":"for the tests"}', MIECO_STEP_DURATION="1.5")


def run(folder, words, **more):
    p = subprocess.run([PROGRAM] + words, cwd=folder, env=ENV, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120, **more)
    return p.returncode, p.stdout, p.stderr.decode("utf-8")


def lines_of(data):
    if data[1:4] in (b"PDF", b"PNG"):  # (Their bytes: tests/full/cli_c.r, and test_figures().)
        return [data[1:4].decode().lower()]
    if b"\0" in data:  # no text
        return ["md5:" + hashlib.md5(data).hexdigest()]
    text = data.decode("utf-8")
    if re.match(r"(<\?xml[^>]*>\s*)?<svg", text):  # (The same.)
        return ["svg"]
    if not text:
        return []
    return text.split("\n")[:-1] if text.endswith("\n") else text.split("\n")


def content(path):
    with open(path, "rb") as f:
        data = f.read()
    if path.endswith(".gz"):
        check(data[:2] == b"\x1f\x8b", path + " is gzipped")
        data = gzip.decompress(data)
    return data


#------------------------------------------------------------------------------
# What the program on R gives.
#------------------------------------------------------------------------------
def test_cases(folder):
    with open(os.path.join(HERE, "cases.json"), encoding="utf-8") as f:
        text = f.read()
    version = run(folder, ["--version"])[1].decode().strip().replace("mieco ", "")
    # (The bytes of a moxi file have the version too, where it can't be replaced.)
    same_version = json.loads(text).get("version") == version
    doc = json.loads(text.replace("@VERSION@", version))
    for name, lines in doc["files"].items():
        with open(os.path.join(folder, name), "wb") as f:
            f.write(base64.b64decode(lines["base64"]) if isinstance(lines, dict) else "".join(x + "\n" for x in lines).encode("utf-8"))

    for case in doc["cases"]:
        what = "mieco " + " ".join(case["words"])
        status, out, said = run(folder, case["words"])
        check(status == case["status"], what, "status %d, not %d" % (status, case["status"]), said)
        most = 1e-8 if case.get("close") else 1e-12
        check(same_lines(lines_of(out), case.get("out", []), most), what, "standard output:", lines_of(out), "should be", case.get("out", []))
        check(same_lines(said.splitlines(), case.get("said", []), most), what, "standard error:", said.splitlines(), "should be", case.get("said", []))
        files = sorted(x for x in os.listdir(folder) if x.startswith("new"))
        check(files == sorted(case.get("files", {})), what, "files:", files)
        for name in files:
            path = os.path.join(folder, name)
            data = content(path)
            got = lines_of(data)
            if got not in (["svg"], ["pdf"], ["png"]) and b"\0" not in data:
                got.append("end")
            want = case.get("files", {}).get(name)
            if not (EXACT and same_version) and data[:5] == b"\x89MOXI" and want is not None:
                # (Compressed: a last digit that differs changes all of it.)
                want = got if want[0].startswith("md5:") else want
            check(want is not None and same_lines(got, want, most), what, name + ":", got, "should be", want)
            os.remove(path)
        check(not [x for x in os.listdir(folder) if x.startswith(".mieco")], what, "an unfinished file is left")


#------------------------------------------------------------------------------
# What this program alone says.
#------------------------------------------------------------------------------
def test_own(folder):
    status, out, said = run(folder, [])
    check(status == 2 and b"Usage:" in out, "mieco alone prints its help, with status 2")
    status, out, said = run(folder, ["--help"])
    check(status == 0 and b"weighted_unifrac" in out and b"--samples" in out, "mieco --help")
    for words in (["alpha_gam", "--x", "x"], ["alpha_gam", "--help"], ["check", "ord_surface"]):
        status, out, said = run(folder, words + ["--messages", "json"])
        last = json.loads(said)
        check(status == 3 and last["class"][0] == "mieco_cli_unsupported" and "R package" in last["message"] and not out, "mieco " + " ".join(words), said)

    status, out, said = run(folder, ["schema", "alpha_gam"])
    check(status == 3 and "R package" in said and not out, "mieco schema alpha_gam", said)
    status, out, said = run(folder, ["schema"])
    schema = json.loads(out.decode("utf-8"))
    help_ = run(folder, ["--help"])[1].decode("utf-8")
    check(status == 0 and len(schema) > 240 and all(v["fn"] == k and k in help_ for k, v in schema.items()), "mieco schema", said)

    # Names of files in any script, and a link, which stays one.
    name = "t\u00e4bl\u4e2d.tsv"
    with open(os.path.join(folder, name), "wb") as f:
        f.write(b"id\tS1\tS2\nF1\t1\t2\n")
    status, out, said = run(folder, ["bray", "--counts", name, "--out", "new\u00e9.tsv", "--call", "-"])
    check(status == 0 and os.path.exists(os.path.join(folder, "new\u00e9.tsv")) and json.loads(out.decode("utf-8"))["inputs"]["counts"]["file"] == name, "a file named " + ascii(name), said)
    if os.name == "posix" and "--close" not in sys.argv:   # (Not a program for Windows, under Wine.)
        with open(os.path.join(folder, "target.tsv"), "w") as f:
            f.write("old")
        os.symlink("target.tsv", os.path.join(folder, "link.tsv"))
        status, out, said = run(folder, ["bray", "--counts", name, "--out", "link.tsv"])
        check(status == 0 and os.path.islink(os.path.join(folder, "link.tsv")) and content(os.path.join(folder, "target.tsv")).startswith(b"item1"), "--out to a link", said)
        # (Where /dev can be written in: both programs look at the folder first.)
        if os.path.exists("/dev/full") and os.access("/dev", os.W_OK):
            status, out, said = run(folder, ["bray", "--counts", name, "--out", "/dev/full"])
            check(status == 1 and "can't be written" in said, "a disk that is full", said)

    # Gzipped files, whatever wrote them.
    table = "id\t" + "\t".join("S%d" % k for k in range(300)) + "\n" + "".join("F%d\t" % j + "\t".join(str((j * k * 7919) % 101) for k in range(300)) + "\n" for j in range(1, 60))
    with open(os.path.join(folder, "big.tsv"), "w", newline="") as f:
        f.write(table)
    want = run(folder, ["euclidean", "--counts", "big.tsv"])
    check(want[0] == 0 and len(want[1]) > 500000, "300 samples", want[2])
    raw = table.encode()
    for what, data in {
        "level 0": gzip.compress(raw, 0), "level 1": gzip.compress(raw, 1), "level 9": gzip.compress(raw, 9),
        "two members": gzip.compress(raw[:1000]) + gzip.compress(raw[1000:]), "bytes after its end": gzip.compress(raw) + b"\0" * 100,
        "a name": b"\x1f\x8b\x08\x1a" + bytes(6) + b"name\0comment\0" + b"xx" + gzip.compress(raw)[10:],
    }.items():
        with open(os.path.join(folder, "big.dat"), "wb") as f:
            f.write(data)
        got = run(folder, ["euclidean", "--counts", "big.dat"])
        check(got[:2] == want[:2], "a gzipped table: " + what, got[2])
    status, out, said = run(folder, ["euclidean", "--counts", "big.dat", "--out", "new.gz", "--result", "newr.moxi.gz"])
    check(status == 0 and content(os.path.join(folder, "new.gz")) == want[1], "a gzipped file, written", said)
    check(content(os.path.join(folder, "newr.moxi.gz"))[:5] == b"\x89MOXI", "a gzipped result file")
    status, out, said = run(folder, ["euclidean", "--counts", "newr.moxi.gz"])   # (The study in it.)
    check(status == 0 and out == want[1], "the study in a gzipped result file", said)
    again = run(folder, ["mpd", "--counts", "same.tsv", "--taxa_dm", "newr.moxi.gz"])
    check(again[0] == 2 and "no file" in again[2], "a missing file", again[2])
    check(os.path.getsize(os.path.join(folder, "new.gz")) < len(want[1]) / 2, "a gzipped file is smaller")


#------------------------------------------------------------------------------
# Figures: PDF and PNG draw what the SVG does (figures.py).
#------------------------------------------------------------------------------
def test_figure(folder, words, png=True, others=True, dpi=75):
    what = "mieco " + " ".join(words)
    data = {}
    for kind in ("svg", "pdf", "png"):
        status, out, said = run(folder, words + ["--plot", "fig." + kind] + (["--plot.dpi", str(dpi)] if kind == "png" else []))
        check(status == 0, what + ", as " + kind, status, said)
        if status:
            return
        with open(os.path.join(folder, "fig." + kind), "rb") as f:
            data[kind] = f.read()
    measured = 0
    for kind, test in (
        ("pdf", lambda: figures.check_pdf(data["svg"], data["pdf"])),
        ("png", lambda: figures.check_png(data["svg"], data["png"], dpi) if png else (0, 0)),
        ("others", lambda: figures.check_others(folder, "fig.pdf", "fig.png", dpi) if others else 0),
    ):
        try:
            got = test()
            if kind == "pdf":
                check(got[0] < 0.011 and got[1] < 0.02, what + ", as PDF: its marks are not where the SVG has them", got)
            if kind == "png":
                measured = got[1]
            check(True, what)
        except figures.Wrong as e:
            check(False, what + ", as " + kind, e)
    return measured


def test_figures(folder):
    with open(os.path.join(HERE, "cases.json"), encoding="utf-8") as f:
        cases = json.load(f)["cases"]
    # Those that draw, and one call more of every function whose result has a plot.
    schema = json.loads(run(folder, ["schema"])[1].decode("utf-8"))
    jobs, seen = [], set()
    for c in cases:
        w = c["words"]
        if c["status"] or not w or w[0] not in schema or "--help" in w or "--plot.format" in w:
            continue
        if "--plot" in w:
            jobs.append(w)
        elif schema[w[0]].get("returns", {}).get("plots") and w[0] not in seen:
            seen.add(w[0])
            jobs.append(w)
    check(len(jobs) > 150, "figures among the cases", len(jobs))
    measured = 0
    for k, w in enumerate(jobs):
        for own, n in (("--out", 2), ("--call", 2), ("--result", 2), ("--part", 3), ("--plot", 2), ("--plot.dpi", 2)):  # (What else it writes.)
            while own in w:
                w = w[: w.index(own)] + w[w.index(own) + n :]
        measured += test_figure(folder, w, k % 3 == 0, k % 6 == 0) or 0
    check(measured > 60, "marks measured in PNG files", measured)

    # Letters of four alphabets, those that the font lacks, and markup in a name.
    main = "Gr\u00f6\u00dfe \u03a9\u03bc\u03ad\u03b3\u03b1 \u0416\u0443\u043a <a & b> \u201cq\u201d \u2265 3 *x*"
    scatter = ["plot_scatter", "--x", "pcoa20.moxi", "--main", main, "--plot.width", "5"]
    test_figure(folder, scatter + ["--plot.height", "4", "--groups", "g3", "--data", "m20.tsv", "--ellipses", "conf"], dpi=110)
    for kind in ("svg", "pdf", "png"):
        name = ["--plot", "fig." + kind]
        status, out, said = run(folder, scatter[:3] + name + ["--main", "\u4e2d e\u0301 \U0001f600"])
        check(status == 0 and ("lacks some letters" in said and "\u4e2d, \u0301, \U0001f600" in said) == (kind != "svg"), "letters that the font lacks, in " + kind, said)
    try:
        with open(os.path.join(folder, "fig.svg"), "rb") as f, open(os.path.join(folder, "fig.pdf"), "rb") as g:
            figures.check_pdf(f.read(), g.read())
        check(True, "boxes")
    except figures.Wrong as e:
        check(False, "a PDF with letters that the font lacks", e)

    # Its size, by the flags; the same bytes again; the format by its name; no figure that is too large.
    for flags, size in ((["--plot.dpi", "50"], (350, 350)), (["--plot.width", "3", "--plot.height", "2.5", "--plot.dpi", "101"], (303, 253)), (["--plot.dpi", "1"], (7, 7)), ([], (1050, 1050))):
        status, out, said = run(folder, scatter[:3] + ["--plot", "fig.dat", "--plot.format", "PNG"] + flags)
        with open(os.path.join(folder, "fig.dat"), "rb") as f:
            w, h, dpi, rows = figures.read_png(f.read())
        check(status == 0 and (w, h) == size, "a PNG of " + " ".join(flags), w, h, said)
    for kind in ("pdf", "png"):
        got = []
        for _ in range(2):
            run(folder, scatter[:3] + ["--plot", "fig." + kind + ".gz", "--plot.format", kind])
            got.append(content(os.path.join(folder, "fig." + kind + ".gz")))
        check(got[0] == got[1] and got[0][1:4] in (b"PDF", b"PNG"), "the same " + kind + " twice, gzipped")
    for flags in (["--plot.dpi", "6000"], ["--plot.width", "300", "--plot.height", "300"], ["--plot.width", "1e300"]):
        status, out, said = run(folder, ["pcoa", "--dm", "bray20.moxi", "--plot", "newbig.png"] + flags)
        check(status == 2 and "too large for a PNG file" in said and not os.path.exists(os.path.join(folder, "newbig.png")), "a PNG of " + " ".join(flags), said)


#------------------------------------------------------------------------------
# Files that are damaged, or meant to do harm: an input error, always.
#------------------------------------------------------------------------------
def test_bad_files(folder):
    table = b"#OTU ID\tS1\tS2\nF1\t1\t2\nF2\t3\t0\n"
    tree = b"((F1:1,F2:2):0.5,F3:1);\n"
    packed = gzip.compress(table)
    files = {
        "a NUL": table[:20] + b"\0" + table[20:], "only NULs": b"\0" * 1000, "Latin-1": table.replace(b"F1", b"F\xe9"), "UTF-16": table.decode().encode("utf-16"),
        "half a letter": b"id\tS1\nF\xe4\xb8", "nothing": b"", "one line's end": b"\n", "tabs": b"\t\t\t\n\t\t\t\n", "a quote": b'"\t"\n"\t"\n',
        "a header": b"id\tS1\tS2\n", "a comment": b"#\n" * 1000, "a long field": b"id\tS1\nF1\t" + b"9" * 5000000 + b"x\n", "a long name": b"id\t" + b"n" * 5000000 + b"\nF1\tx\n",
        "many columns": b"id" + b"\tc" * 300000 + b"\nF1" + b"\t1" * 300000 + b"\n", "rows of other widths": b"id\tS1\nF1\t1\n" + b"F2\t1\t1\n",
        "gzip, cut short": packed[:-9], "gzip, no data": packed[:10], "gzip, one byte": b"\x1f", "gzip, its magic": b"\x1f\x8b", "gzip, a wrong checksum": packed[:-8] + b"abcd" + packed[-4:],
        "gzip, a wrong length": packed[:-1] + b"\x7f", "gzip, bad data": packed[:12] + b"\xff" * 20 + packed[32:], "gzip, a header without an end": b"\x1f\x8b\x08\x08" + bytes(6) + b"x" * 100,
        "bzip2": b"BZh91AY&SY" + bytes(40), "xz": b"\xfd7zXZ\0" + bytes(40),
        "JSON, open": b'{"a":' * 100000, "JSON, deep": b'{"a":' + b"[" * 200000 + b"]" * 200000 + b"}", "JSON, cut short": b'{"a":', "JSON, half a pair": b'{"a":"\\ud800"}',
        "BIOM, no table": b'{"a": 1}', "BIOM, a shape that lies": b'{"matrix_type": "sparse", "matrix_element_type": "int", "shape": [4000000000, 1], "rows": [], "columns": [], "data": []}',
        "BIOM, a cell outside": b'{"matrix_type": "sparse", "matrix_element_type": "int", "shape": [1, 1], "rows": [{"id": "a", "metadata": null}], "columns": [{"id": "b", "metadata": null}], "data": [[0, 7, 1]]}',
        "BIOM, a name twice": b"#OTU ID\tS1\tS1\nF1\t1\t2\n", "BIOM, text": b"#OTU ID\tS1\nF1\tx\n", "BIOM, HDF5": b"\x89HDF\r\n\x1a\n" + bytes(100),
        "a table that is a tree": tree, "a tree without an end": b"(" * 3000000, "a comment without an end": b"[" * 1000, "a name without an end": b"('F1",
    }
    # Moxi files, cut short and changed.
    with open(os.path.join(folder, "study.moxi"), "rb") as f:
        moxi = f.read()
    files.update({
        "moxi, its magic": moxi[:9], "moxi, cut short": moxi[:-100], "moxi, a byte changed": moxi[:700] + bytes([moxi[700] ^ 1]) + moxi[701:],
        "moxi, without its middle": moxi[:500] + moxi[900:], "moxi, gzipped and cut short": gzip.compress(moxi)[:-20], "gzip, a second member cut short": packed + packed[:12],
    })
    for what, data in files.items():
        with open(os.path.join(folder, "bad.dat"), "wb") as f:
            f.write(data)
        for words in (["bray", "--counts", "bad.dat"], ["faith", "--counts", "biom.tsv", "--tree", "bad.dat"], ["mpd", "--counts", "biom.tsv", "--taxa_dm", "bad.dat"], ["run", "bad.dat"],
                      ["alpha_kruskal", "--x", "alpha.tsv", "--data", "bad.dat", "--groups", "site"], ["alpha_kruskal", "--x", "bad.dat", "--data", "meta.tsv", "--groups", "site"],
                      ["alpha_kruskal", "--x", "alpha.tsv", "--groups", "@bad.dat"]):
            status, out, said = run(folder, words + ["--messages", "json"])
            ok = status == 2 and not out
            try:
                ok = ok and json.loads(said.splitlines()[-1])["level"] == "error"
            except (ValueError, IndexError):
                ok = False
            check(ok, "mieco " + " ".join(words) + ", of a file with " + what, status, said)


# Figures of a list of commands, one of tab-separated words a line, run in a folder
# (tests/full/validation/test-cli_c.r): run_cases.py <the program> --figures <folder> <list>
if "--figures" in sys.argv:
    folder, name = sys.argv[sys.argv.index("--figures") + 1 :][:2]
    with open(os.path.join(folder, name), encoding="utf-8") as f:
        for k, line in enumerate(f.read().splitlines()):
            test_figure(folder, line.split("\t"), k % 4 == 0, k % 8 == 0)
    print("%d checks, %d failed" % (n_checks, failed))
    sys.exit(1 if failed else 0)

with tempfile.TemporaryDirectory() as folder:
    test_cases(folder)
    test_figures(folder)
    test_own(folder)
    test_bad_files(folder)
print("%d checks, %d failed%s" % (n_checks, failed, "" if EXACT else " (numbers to 1e-12, or 1e-8)"))
sys.exit(1 if failed else 0)
