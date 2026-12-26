# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

from pathlib import Path

import pytest

DATA = Path(__file__).parent / "data"


@pytest.fixture
def data():
    return DATA


def result_files():
    """The result files that R wrote, by name."""
    return sorted(p.stem for p in DATA.glob("*.moxi"))
