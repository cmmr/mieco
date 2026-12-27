# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


class Error(RuntimeError):
    """A computation failed, on input that was valid (R's ``mieco_error``)."""


class InputError(ValueError):
    """The data or an argument is wrong (R's ``mieco_input_error``).

    ``arg`` is the argument at fault, ``sample`` the sample's name or
    position, or the first one's, ``samples`` a list of all of them, and
    ``columns`` the columns of the metadata, where the error names them; else
    None. ``kind`` is the class that R gives it, where it has one of its own
    (``"mieco_match_error"``).

    One of :func:`mieco.check` has a ``code`` too, which says what is wrong whatever the
    words (``"unknown_column"``; R's ``?mieco_resolve``, "Codes"), the ``levels`` or
    ``features`` concerned, and ``problems``, all that are wrong with the call.
    """

    def __init__(self, message, arg=None, sample=None, samples=None, columns=None, kind=None, code=None, levels=None, features=None, problems=None):
        super().__init__(message)
        self.arg = arg
        self.sample = sample if sample is not None or not samples else samples[0]
        self.samples = samples if samples is not None or sample is None else [sample]
        self.columns = columns
        self.kind = kind
        self.code = code
        self.levels = levels
        self.features = features
        self.problems = problems

    def __reduce__(self):
        fields = (self.arg, self.sample, self.samples, self.columns, self.kind, self.code, self.levels, self.features, self.problems)
        return type(self), (self.args[0], *fields)


class NotNativeError(Error, NotImplementedError):
    """mieco can do this in R, but its core can't yet.

    ``fn`` is the function's name, and ``mieco.has(fn)`` tells beforehand
    whether the core has it at all. When it has, but not for the arguments
    given, which are valid, ``arg`` names the one that asks for what it lacks;
    else ``arg`` is None.
    """

    def __init__(self, fn, known=True, arg=None, message=None):
        self.fn = fn
        self.known = known
        self.arg = arg
        self.message = message
        if message is None:
            message = (
                f"{fn}() is not in mieco's core yet, so Python can't run it: use the R package, "
                "or its command line (mieco.functions() lists what there is)."
                if known
                else f"mieco has no function {fn}()."
            )
        super().__init__(message)

    def __reduce__(self):
        return type(self), (self.fn, self.known, self.arg, self.message)


class MiecoWarning(UserWarning):
    """A warning from mieco's core.

    ``kind`` is the class that R gives it, where it has one of its own
    (``"mieco_invalid_distances"``), and ``samples`` the names (or positions,
    as text) of the samples it is about; else both are None. Samples left out
    for a missing value (``"mieco_na_dropped"``) come with ``columns``, the
    columns or arguments that lack it, and ``n_dropped`` and ``n_used``, how
    many were left out and kept.
    """

    def __init__(self, message, kind=None, samples=None, columns=None, n_dropped=None, n_used=None):
        super().__init__(message)
        self.kind = kind
        self.samples = samples
        self.columns = columns
        self.n_dropped = n_dropped
        self.n_used = n_used

    def __reduce__(self):
        return type(self), (self.args[0], self.kind, self.samples, self.columns, self.n_dropped, self.n_used)
