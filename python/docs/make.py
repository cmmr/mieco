# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""Writes the package's reference as web pages, from its docstrings.

    pip install '.[docs]' && python python/docs/make.py [folder, by default site]

A page for the package and its classes, and one for each topic's functions. It uses
pdoc alone; the pages are plain files, which any server or none can show.
"""

import importlib.machinery
import inspect
import sys
import types
import warnings
from pathlib import Path

import pdoc
import pdoc.doc
import pdoc.render

import mieco
from mieco._functions import TOPICS


def topic_modules():
    """The functions of each topic as a module: the package has them all in one."""
    names = []
    for key, (heading, fns) in TOPICS.items():
        name = f"mieco.{key}"
        page = types.ModuleType(name, f"# {heading}\n\n{len(fns)} functions, each in `mieco` itself: `mieco.{fns[0]}()`.")
        page.__spec__ = importlib.machinery.ModuleSpec(name, None)
        page.__all__ = list(fns)
        for fn in fns:
            described = inspect.unwrap(getattr(mieco, fn))
            page.__dict__[fn] = types.FunctionType(described.__code__, described.__globals__, fn, described.__defaults__)
            page.__dict__[fn].__kwdefaults__ = described.__kwdefaults__
            page.__dict__[fn].__annotations__ = described.__annotations__
            page.__dict__[fn].__doc__ = described.__doc__
            page.__dict__[fn].__module__ = name
        sys.modules[name] = page
        names.append(name)
    return names


def main():
    # Types are shown as the source has them (`Counts`), not as all that they stand for.
    warnings.filterwarnings("ignore", "Error parsing type annotation")
    folder = Path(sys.argv[1] if len(sys.argv) > 1 else "site")
    names = topic_modules()
    lines = [f"* [{heading}](mieco/{key}.html): {', '.join(f'`{fn}`' for fn in fns)}" for key, (heading, fns) in TOPICS.items()]
    readme = (Path(__file__).parents[1] / "README.md").read_text(encoding="utf-8")
    mieco.__doc__ = readme + "\n## The functions, by topic\n\n" + "\n".join(lines) + "\n"
    mieco.__all__ = [n for n in mieco.__all__ if n not in mieco._functions.__all__]
    pdoc.render.configure(docformat="numpy", show_source=False, footer_text=f"mieco {mieco.__version__}")
    pdoc.pdoc("mieco", *names, output_directory=folder)
    print(f"{folder}/mieco.html, and {len(names)} pages in {folder}/mieco/")


if __name__ == "__main__":
    main()
