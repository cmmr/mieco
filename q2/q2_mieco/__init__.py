# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""QIIME 2 plugin for mieco."""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("q2-mieco")
except PackageNotFoundError:  # run from its folder
    __version__ = "0.0.0"
