# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written by data-raw/bindings/python_functions.py: do not edit by hand.

# mypy: disable-error-code=empty-body

"""Plotting and Printing."""

from __future__ import annotations

from typing import Union

from .._call import native
from .._result import Result
from .._types import DEFAULT

__all__ = [
    "split_level",
]


@native
def split_level(
    x: Result,
    level: Union[str, int],
) -> Result:
    """Splitting an Analysis by a Column.

    With `split`, a function runs its analysis once within each level of a column of the sample metadata
    (each body site, each sex, each time point), on that level's samples alone, and returns the results
    together: one table, with p-values adjusted over all the levels, and plots with a panel per level.
    `split_level()` takes one level's result back out.

    Parameters
    ----------
    x : Result
        A result made with `split`.
    level : str or int
        The level: its name (a value of the split column), or its number, in the order of
        `to_frame("levels")`.

    Returns
    -------
    Result
        Of kind `alpha_kruskal`, `alpha_test`. Its tables, for `to_frame()`: `"tests"`, `"pairwise"`.

        `split_level()`: the level's own result, as the function returns it without `split`, for this
        level's samples: its p-values are adjusted within the level only, if at all. An error for a
        level that couldn't be tested, with the reason.

    References
    ----------
    Gelman, A., & Stern, H. (2006). The difference between "significant" and "not significant" is not
    itself statistically significant. *The American Statistician*, 60(4), 328-331.
    https://doi.org/10.1198/000313006X152649

    Nieuwenhuis, S., Forstmann, B. U., & Wagenmakers, E.-J. (2011). Erroneous analyses of interactions
    in neuroscience: a problem of significance. *Nature Neuroscience*, 14(9), 1105-1107.
    https://doi.org/10.1038/nn.2886

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> adiv = mieco.shannon(study)
    >>> by_diet = mieco.alpha_kruskal(adiv, groups="visit", data=study, split="diet")
    >>> r = mieco.split_level(by_diet, level="control")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mieco_split.html
    """
