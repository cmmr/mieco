# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


class Error(RuntimeError):
    """A computation failed, on input that was valid (R's ``mieco_error``)."""


class InputError(ValueError):
    """The data or an argument is wrong (R's ``mieco_input_error``).

    ``arg`` is the argument at fault, and ``sample`` the sample's name or
    position, where the error names them; else None.
    """

    def __init__(self, message, arg=None, sample=None):
        super().__init__(message)
        self.arg = arg
        self.sample = sample

    def __reduce__(self):
        return type(self), (self.args[0], self.arg, self.sample)


class NotNativeError(Error, NotImplementedError):
    """mieco has the function in R, but its core can't run it yet.

    ``fn`` is the function's name. ``mieco.has(fn)`` tells beforehand.
    """

    def __init__(self, fn, known=True):
        self.fn = fn
        self.known = known
        super().__init__(
            f"{fn}() is not in mieco's core yet, so Python can't run it: use the R package, "
            "or its command line (mieco.functions() lists what there is)."
            if known
            else f"mieco has no function {fn}()."
        )

    def __reduce__(self):
        return type(self), (self.fn, self.known)


class MiecoWarning(UserWarning):
    """A warning from mieco's core."""
