# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""The recipe of conda/mieco/ (one package, the program and the Python package), ready to build: of the tree as it is, or of a release.

    python conda/recipe.py --out recipe              # a tarball of the tree's files, and the recipe that builds it
    python conda/recipe.py --release v0.1.0 --out recipe   # GitHub's tarball of that tag: what bioconda takes

The recipe in the repository has no checksum, and its version is held to DESCRIPTION's here.
"""

import argparse
import hashlib
import re
import shutil
import subprocess
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main():
    args = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    args.add_argument("--release", help="a tag on GitHub")
    args.add_argument("--out", type=Path, required=True, help="a folder to make")
    args = args.parse_args()

    version = re.search(r"^Version:\s*(\S+)", (ROOT / "DESCRIPTION").read_text(encoding="utf-8"), re.M)[1]
    recipe = (ROOT / "conda/mieco/meta.yaml").read_text(encoding="utf-8")
    if f'{{% set version = "{version}" %}}' not in recipe:
        raise SystemExit(f"conda/mieco/meta.yaml is not at DESCRIPTION's version, {version}.")
    if args.release and args.release != f"v{version}":
        raise SystemExit(f"The tag of version {version} is v{version}, not {args.release}.")
    shutil.copytree(ROOT / "conda/mieco", args.out)

    if args.release:
        with urllib.request.urlopen(f"https://github.com/cmmr/mieco/archive/refs/tags/{args.release}.tar.gz") as f:
            data = f.read()
    else:
        # What is committed or about to be, under one folder, as GitHub's tarball has it.
        tarball = args.out.resolve().parent / f"mieco-{version}.tar.gz"
        files = subprocess.run(
            ["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"], cwd=ROOT, check=True, capture_output=True
        ).stdout
        files = b"\0".join(f for f in files.split(b"\0") if f and (ROOT / f.decode()).exists())
        list = args.out / "files"
        list.write_bytes(files)
        # (GNU's and BSD's tar both have --null and -T, and each its own way to add a folder.)
        gnu = b"GNU" in subprocess.run(["tar", "--version"], capture_output=True).stdout
        folder = ["--transform", f"s,^,mieco-{version}/,"] if gnu else ["-s", f",^,mieco-{version}/,"]
        subprocess.run(["tar", "-czf", tarball, "--null", "-T", list.resolve(), *folder], cwd=ROOT, check=True)
        list.unlink()
        data = tarball.read_bytes()
        recipe = re.sub(r"^  url: .*$", f"  url: {tarball.as_uri()}", recipe, count=1, flags=re.M)
    sha = hashlib.sha256(data).hexdigest()
    recipe = re.sub(r'(set sha256 = ")0{64}"', rf'\g<1>{sha}"', recipe)
    (args.out / "meta.yaml").write_text(recipe, encoding="utf-8")
    print(f"{args.out}/meta.yaml: version {version}, sha256 {sha}")


if __name__ == "__main__":
    main()
