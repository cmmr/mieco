# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""The settings of the package, ``mieco.options``."""

from typing import Optional


class Options:
    """The settings of mieco in this process: ``mieco.options``.

    ``key_defaults``
        Whether functions take the subjects, the times, the batches and the negative controls
        of the samples from what a :class:`mieco.Dataset` says of them (its ``keys``, and a
        column ``samp_category``), where they aren't given. ``True`` or ``False``; ``None``, the
        default, leaves it to the environment variable ``MIECO_KEY_DEFAULTS`` (``1`` or ``true``:
        on; unset, empty, ``0`` or ``false``: off).

        On, a paired test is paired without ``subjects``, for one. Every call says what it took to
        the logger ``mieco``, at the level INFO, and :attr:`mieco.Result.history` has it. An argument that is
        given is used in any case, also ``None``: ``mieco.da_wilcoxon(study, "arm",
        subjects=None)`` is unpaired. Off, an argument that a function can't do without is
        an error when it isn't given, whatever the dataset says. R's ``?mieco_key_defaults`` lists the
        arguments of each function.

    >>> import mieco
    >>> study = mieco.example()
    >>> study.keys["subject"]
    'subject'
    >>> mieco.options.key_defaults = True
    >>> mieco.nmit(study).history[-1]["args"]["subjects"]
    'subject'
    >>> mieco.options.key_defaults = None
    """

    __slots__ = ("_key_defaults",)

    def __init__(self) -> None:
        self._key_defaults: Optional[bool] = None

    @property
    def key_defaults(self) -> Optional[bool]:
        return self._key_defaults

    @key_defaults.setter
    def key_defaults(self, value: Optional[bool]) -> None:
        if value is not None and not isinstance(value, bool):
            raise TypeError(f"mieco.options.key_defaults must be True, False or None, not {value!r}.")
        self._key_defaults = value

    def __repr__(self) -> str:
        return f"<mieco.options: key_defaults = {self._key_defaults}>"


options = Options()
