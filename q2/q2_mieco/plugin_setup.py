# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

from qiime2.plugin import CitationRecord, Citations, Plugin

import mieco
import q2_mieco

from ._actions import register

plugin = Plugin(
    name="mieco",
    version=q2_mieco.__version__,
    website="https://github.com/cmmr/mieco",
    package="q2_mieco",
    user_support_text="https://github.com/cmmr/mieco/issues",
    citations=Citations(
        {
            "mieco": CitationRecord(
                "misc",
                {
                    "title": f"mieco {mieco.__version__}: Parallel and Memory-Efficient Microbial Ecology Analysis",
                    "author": "Smith, Daniel P.",
                    "year": "2026",
                    "url": "https://github.com/cmmr/mieco",
                },
            )
        }
    ).values(),
    description=(
        "Microbial ecology statistics from mieco, in parallel C: diversity, distances, ordination, tests of "
        "distances and of diversity, differential abundance, longitudinal analyses. The actions have the names and parameters "
        "of mieco's functions in R and Python, and give the same numbers."
    ),
    short_description="Microbial ecology statistics in parallel C.",
)

register(plugin)
