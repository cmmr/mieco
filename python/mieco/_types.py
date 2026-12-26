# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""What the functions take, for type checkers and editors. README.md, "Types", has the rules."""

import os
from typing import TYPE_CHECKING, Any, Mapping, Sequence, Union

import numpy as np

from ._result import Dataset, Result

if TYPE_CHECKING:
    import pandas as pd
    import scipy.sparse as sp

__all__ = ["Alpha", "Columns", "Counts", "Distances", "Features", "Matrix", "Metadata", "Samples", "Table", "Tree", "Values"]


class _Default:
    __slots__ = ()

    def __repr__(self) -> str:
        return "<default>"


#: The default of an argument that the core works out itself, as ``cpus``.
DEFAULT: Any = _Default()

Rows = Sequence[Sequence[float]]

#: A table of counts, with the samples in rows unless ``margin=2``.
Counts = Union[Dataset, Result, np.ndarray, "pd.DataFrame", "sp.sparray", "sp.spmatrix", Rows]
#: Metadata, a row per sample.
Metadata = Union["pd.DataFrame", Mapping[str, Any], Dataset, Result]
#: Distances between samples: a result, or a square array.
Distances = Union[Result, np.ndarray, "pd.DataFrame"]
#: A tree: a result, Newick text, a file of it, or a study that has one.
Tree = Union[Result, str, "os.PathLike[str]", Dataset]
#: One value per sample, or the name of the column of the metadata that has them.
Samples = Union[str, Sequence[Any], np.ndarray, "pd.Series[Any]", "pd.Categorical"]
#: Names of columns, or of levels.
Columns = Union[str, Sequence[str]]
#: Features by name, or by position from 1.
Features = Union[str, int, Sequence[str], Sequence[int]]
#: One value per sample, or a table with a column per metric.
Alpha = Union[Result, np.ndarray, "pd.Series[Any]", "pd.DataFrame", Sequence[float], Rows]
#: A table of numbers, or a result that is one.
Matrix = Union[Result, np.ndarray, "pd.DataFrame", Rows]
#: Any table.
Table = Union["pd.DataFrame", np.ndarray, Mapping[str, Any], Result]
#: Numbers.
Values = Union[np.ndarray, "pd.Series[Any]", Sequence[float]]
