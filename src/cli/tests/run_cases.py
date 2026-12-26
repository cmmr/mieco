#!/usr/bin/env python3
# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
"""The command-line program in C against what mieco's program on R gives for
the same commands (cases.json, which data-raw/cli_cases.r writes), and on
files that no program should be able to trip over. Python's standard library
alone; run by CTest:  python3 run_cases.py <the program>

On Linux on x86-64 the bytes must be the same. Elsewhere the C library's exp()
and log() may differ in the last bit, so numbers may differ by 1e-12 of
themselves there, and with --close (a program run by an emulator)."""

import base64
import gzip
import json
import os
import platform
import re
import subprocess
import sys
import tempfile

PROGRAM = os.path.abspath(sys.argv[1])
HERE = os.path.dirname(os.path.abspath(__file__))
EXACT = "--close" not in sys.argv and sys.platform.startswith("linux") and platform.machine() in ("x86_64", "AMD64")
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


def same_lines(got, want):
    if got == want:
        return True
    if EXACT or len(got) != len(want):
        return False
    for g, w in zip(got, want):
        if NUMBER.sub("#", g) != NUMBER.sub("#", w):
            return False
        for a, b in zip(NUMBER.findall(g), NUMBER.findall(w)):
            if a != b and abs(float(a) - float(b)) > 1e-12 * max(abs(float(a)), abs(float(b)), 1e-3):
                return False
    return True


# (The time that files say they were written.)
ENV = dict(os.environ, SOURCE_DATE_EPOCH="1700000000")


def run(folder, words, **more):
    p = subprocess.run([PROGRAM] + words, cwd=folder, env=ENV, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120, **more)
    return p.returncode, p.stdout, p.stderr.decode("utf-8")


def bare(lines):
    """Without what differs by design (plans/cli_native.md)."""
    out = []
    for x in lines:
        if x.startswith("Plots (--plot.type)"):
            if out[-1:] == [""]:
                out.pop()
        elif not x.startswith('"methods":'):
            out.append(x)
    for k, x in enumerate(out):
        if x.startswith("What to write ("):
            return out[:k]
    return out


def lines_of(data):
    if b"\0" in data:  # no text
        return ["base64:" + base64.b64encode(data).decode("ascii")]
    text = data.decode("utf-8")
    if not text:
        return []
    return bare(text.split("\n")[:-1] if text.endswith("\n") else text.split("\n"))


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
    doc = json.loads(text.replace("@VERSION@", version))
    for name, lines in doc["files"].items():
        with open(os.path.join(folder, name), "wb") as f:
            f.write(base64.b64decode(lines["base64"]) if isinstance(lines, dict) else "".join(x + "\n" for x in lines).encode("utf-8"))

    for case in doc["cases"]:
        what = "mieco " + " ".join(case["words"])
        status, out, said = run(folder, case["words"])
        check(status == case["status"], what, "status %d, not %d" % (status, case["status"]), said)
        check(same_lines(lines_of(out), case.get("out", [])), what, "standard output:", lines_of(out), "should be", case.get("out", []))
        check(same_lines(said.splitlines(), case.get("said", [])), what, "standard error:", said.splitlines(), "should be", case.get("said", []))
        files = sorted(x for x in os.listdir(folder) if x.startswith("new"))
        check(files == sorted(case.get("files", {})), what, "files:", files)
        for name in files:
            path = os.path.join(folder, name)
            data = content(path)
            got = lines_of(data) + ([] if b"\0" in data else ["end"])
            want = case.get("files", {}).get(name)
            if not EXACT and b"\0" in data and want is not None:
                # (Compressed: a last digit that differs changes all of it.)
                want = got if data[:5] == base64.b64decode(want[0][7:])[:5] else want
            check(want is not None and same_lines(got, want), what, name + ":", got, "should be", want)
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
    for words in (["permanova", "--dm", "x"], ["permanova", "--help"], ["bray", "--counts", "biom.tsv", "--plot", "x.svg"], ["check", "pcoa"]):
        status, out, said = run(folder, words + ["--messages", "json"])
        last = json.loads(said)
        check(status == 3 and last["class"][0] == "mieco_cli_unsupported" and "R package" in last["message"] and not out, "mieco " + " ".join(words), said)

    status, out, said = run(folder, ["schema", "permanova"])
    check(status == 3 and "R package" in said and not out, "mieco schema permanova", said)
    status, out, said = run(folder, ["schema"])
    schema = json.loads(out.decode("utf-8"))
    help_ = run(folder, ["--help"])[1].decode("utf-8")
    check(status == 0 and len(schema) > 90 and all(v["fn"] == k and k in help_ for k, v in schema.items()), "mieco schema", said)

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
    status, out, said = run(folder, ["euclidean", "--counts", "big.dat", "--out", "new.gz", "--result", "newr.json.gz"])
    check(status == 0 and content(os.path.join(folder, "new.gz")) == want[1], "a gzipped file, written", said)
    doc = json.loads(content(os.path.join(folder, "newr.json.gz")))
    check(len(doc["value"]["base64"]) == 4 * ((300 * 299 // 2 * 8 + 2) // 3), "a gzipped result file")
    again = run(folder, ["mpd", "--counts", "same.tsv", "--taxa_dm", "newr.json.gz"])
    check(again[0] == 2 and "no file" in again[2], "a missing file", again[2])
    check(os.path.getsize(os.path.join(folder, "new.gz")) < len(want[1]) / 2, "a gzipped file is smaller")


#------------------------------------------------------------------------------
# Files that are damaged, or meant to do harm: an input error, always.
#------------------------------------------------------------------------------
def test_bad_files(folder):
    table = b"#OTU ID\tS1\tS2\nF1\t1\t2\nF2\t3\t0\n"
    tree = b"((F1:1,F2:2):0.5,F3:1);\n"
    packed = gzip.compress(table)
    node = b'{"mieco_result":1,"value":'
    files = {
        "a NUL": table[:20] + b"\0" + table[20:], "only NULs": b"\0" * 1000, "Latin-1": table.replace(b"F1", b"F\xe9"), "UTF-16": table.decode().encode("utf-16"),
        "half a letter": b"id\tS1\nF\xe4\xb8", "nothing": b"", "one line's end": b"\n", "tabs": b"\t\t\t\n\t\t\t\n", "a quote": b'"\t"\n"\t"\n',
        "a header": b"id\tS1\tS2\n", "a comment": b"#\n" * 1000, "a long field": b"id\tS1\nF1\t" + b"9" * 5000000 + b"x\n", "a long name": b"id\t" + b"n" * 5000000 + b"\nF1\tx\n",
        "many columns": b"id" + b"\tc" * 300000 + b"\nF1" + b"\t1" * 300000 + b"\n", "rows of other widths": b"id\tS1\nF1\t1\n" + b"F2\t1\t1\n",
        "gzip, cut short": packed[:-9], "gzip, no data": packed[:10], "gzip, one byte": b"\x1f", "gzip, its magic": b"\x1f\x8b", "gzip, a wrong checksum": packed[:-8] + b"abcd" + packed[-4:],
        "gzip, a wrong length": packed[:-1] + b"\x7f", "gzip, bad data": packed[:12] + b"\xff" * 20 + packed[32:], "gzip, a header without an end": b"\x1f\x8b\x08\x08" + bytes(6) + b"x" * 100,
        "bzip2": b"BZh91AY&SY" + bytes(40), "xz": b"\xfd7zXZ\0" + bytes(40),
        "JSON, open": b'{"a":' * 100000, "JSON, deep": b'{"a":' + b"[" * 200000 + b"]" * 200000 + b"}", "JSON, cut short": node, "JSON, a word": node + b"nul}", "JSON, no node": node + b"3}",
        "JSON, half a pair": node + b'{"type":"\\ud800"}}', "JSON, a table too large": node + b'{"type":"double","dim":[65536,65536],"values":[1]}}',
        "JSON, rows too many": node + b'{"type":"list","row_names":2147483647,"values":[{"type":"double","values":[1]}]}}',
        "JSON, a sparse table too large": node + b'{"type":"list","class":["dgCMatrix"],"names":["i","p","x","Dim"],"values":[{"type":"integer","values":[0]},{"type":"integer","values":[0,1]},'
                                          b'{"type":"double","values":[1]},{"type":"integer","values":[2147483647,1]}]}}',
        "JSON, a tree with odd numbers": node + b'{"type":"list","class":["phylo"],"names":["edge","Nnode","tip.label","edge.length"],"values":[{"type":"integer","dim":[4,2],"values":[null,4,5,5,5,3,1,2]},'
                                         b'{"type":"integer","values":[2147483647]},{"type":"string","values":["F1","F2","F3"]},{"type":"double","values":[1,2,3,4]}]}}',
        "JSON, nodes deep": node + b'{"type":"list","values":[' * 400 + b"]}" * 400 + b"}",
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


with tempfile.TemporaryDirectory() as folder:
    test_cases(folder)
    test_own(folder)
    test_bad_files(folder)
print("%d checks, %d failed%s" % (n_checks, failed, "" if EXACT else " (numbers to 1e-12)"))
sys.exit(1 if failed else 0)
