# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""mieco: microbial ecology statistics, from the C library that the R package mieco uses.

Each of mieco's functions that the library runs is a function here, with help of its
own (``help(mieco.permanova)``); ``mieco.functions()`` lists them, and
``mieco.call(name, ...)`` is the same by name. They return a `Result`, which `read_result`
reads from the files that R's mieco and its command line write. `Dataset`
is a study, from `read_moxi`, `read_biom` or objects. For programs, a form say, `schema`
describes every function, `check` checks a call without running it, and `resolve` says which
arguments apply.

>>> import mieco
>>> study = mieco.example()
>>> study
<mieco.Dataset: counts, 36 samples by 30 features
  samples: P01d00, P01d07, P01d14, P02d00, P02d07, P02d14, ...
  features: Bacteroides, Phocaeicola, Prevotella, Alistipes, Parabacteroides, Odoribacter, ...
  data: diet, subject, day, visit, site, run, ...
  taxonomy: Phylum, Class, Order, Family, Genus
  keys: subject = subject, time = day
  tree>
>>> test = mieco.permanova(mieco.bray(study), "~ diet * day", data=study, by="terms")
>>> test.kind
['permanova', 'test']
>>> table = test.to_frame("table")
"""

from typing import Any

from . import _core, _functions, _schema
from ._call import call, functions, has
from ._dataset import example, read_biom, read_moxi, read_result, write_biom
from ._errors import Error, InputError, MiecoWarning, NotNativeError
from ._functions import *  # noqa: F403
from ._node import NA, Node, is_na
from ._options import options
from ._plot import Figure
from ._result import Dataset, Result
from ._schema import check, resolve, schema
from ._version import pep440

__version__: str = pep440(_core.version())

__all__ = [
    "NA",
    "Dataset",
    "Error",
    "Figure",
    "InputError",
    "MiecoWarning",
    "Node",
    "NotNativeError",
    "Result",
    "call",
    "check",
    "example",
    "functions",
    "has",
    "is_na",
    "options",
    "read_biom",
    "read_moxi",
    "read_result",
    "resolve",
    "schema",
    "write_biom",
]

__all__ += _functions.__all__


def __getattr__(name: str) -> Any:
    if not name.startswith("_") and _schema.known(name):
        raise AttributeError(str(NotNativeError(name)))
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
