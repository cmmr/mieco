# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""mieco: microbial ecology statistics, from the C library that the R package mieco uses.

``mieco.functions()`` lists the functions that Python can run so far. Each is
a function here, with its arguments and help from R's; ``mieco.call(name, ...)``
is the same by name. They return a :class:`Result`, which :func:`read_result`
reads from the files that R's mieco and its command line write. :class:`Dataset`
is a study, from :func:`read_moxi`, :func:`read_biom` or objects.
"""

from . import _core, _schema
from ._call import call, functions, has, make_function
from ._errors import Error, InputError, MiecoWarning, NotNativeError
from ._dataset import read_biom, read_moxi, read_result, write_biom
from ._node import NA, Node, is_na
from ._plot import Figure
from ._result import Dataset, Result
from ._version import pep440

__version__ = pep440(_core.version())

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
    "functions",
    "has",
    "is_na",
    "read_biom",
    "read_moxi",
    "read_result",
    "write_biom",
]

# A function for each of the core's. (No name of R's is one of those above.)
_native = {fn: make_function(fn) for fn in functions() if fn not in __all__}
globals().update(_native)
__all__ += list(_native)


def __getattr__(name):
    if not name.startswith("_") and _schema.known(name):
        raise AttributeError(str(NotNativeError(name)))
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
