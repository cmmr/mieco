# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""What a type checker should accept, and what it shouldn't: `mypy python/tests/typing_sample.py` in python.yaml."""

import numpy as np
import pandas as pd

import mieco

study: mieco.Dataset = mieco.example()
table: pd.DataFrame = mieco.shannon(study).to_frame()
dm: mieco.Result = mieco.bray(np.eye(4), norm="percent")
mieco.permanova(dm, groups=["a", "a", "b", "b"], permutations=99)
mieco.permanova(dm, "~ diet", pd.DataFrame({"diet": ["a", "a", "b", "b"]}), by="margin")
mieco.alpha_power(effect_size=0.5, power=0.8)
mieco.permanova(dm, by="nothing")  # type: ignore[arg-type]
mieco.shannon()  # type: ignore[call-arg]
mieco.shannon(study, dept=3)  # type: ignore[call-arg]
bars: mieco.Figure = mieco.plot_composition(study, groups="diet", width=9)
square: "np.ndarray" = dm.to_square()
