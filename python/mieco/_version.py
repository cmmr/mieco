# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

import re


def pep440(version):
    """mieco's version, as DESCRIPTION has it, as Python writes versions.

    R marks a version in development by a fourth number: 0.1.0.9000 comes after
    0.1.0 and before 0.1.1. In Python that is 0.1.0.post0.dev9000.
    (pyproject.toml says the same with a regular expression, to name the wheel;
    a test compares the two.)
    """
    return re.sub(r"^(\d+\.\d+\.\d+)[.-](\d+)$", r"\1.post0.dev\2", version)
