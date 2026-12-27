# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""FeatureData[MiecoDifferential]: a differential abundance result of mieco's, every column and table of it.

QIIME 2's own FeatureData[Differential] takes numbers alone, a row per feature. mieco's have a row per feature and
covariate (or comparison, or level of a split), with text too: what is compared, why a feature was left out.

An artifact of the type is a folder of two files, both made from the same result:

    differentials.tsv   the result's table as text, with the columns that R, Python and the command line give
    result.moxi         the whole result: its other tables, the settings, the call. What is read back here.
"""

import csv

import pandas as pd
import qiime2
from q2_types.feature_data import DifferentialFormat, FeatureData
from qiime2.plugin import SemanticType, ValidationError, model

import mieco

from . import _convert

MiecoDifferential = SemanticType("MiecoDifferential", variant_of=FeatureData.field["type"])


class DifferentialsTsvFormat(model.TextFileFormat):
    """Tab-separated: a line of names, `feature` among them, and a row per feature and covariate."""

    def _validate_(self, level):
        with self.open() as f:
            rows = csv.reader(f, delimiter="\t")
            names = next(rows, [])
            if "feature" not in names or len(set(names)) != len(names):
                raise ValidationError("The first line must name the columns, each once, and `feature` among them.")
            for n, row in enumerate(rows, 2):
                if level == "min" and n > 20:
                    break
                if len(row) != len(names):
                    raise ValidationError(f"Line {n} has {len(row)} fields, and the first has {len(names)}.")


class ResultFormat(model.BinaryFileFormat):
    """A result of mieco's in a moxi file."""

    def _validate_(self, level):
        try:
            result = mieco.read_result(str(self))
        except Exception as e:
            raise ValidationError(f"Not a result of mieco's: {e}") from e
        if "da" not in result.kind:
            raise ValidationError("Not a result of differential abundance.")


class MiecoDifferentialDirectoryFormat(model.DirectoryFormat):
    table = model.File("differentials.tsv", format=DifferentialsTsvFormat)
    result = model.File("result.moxi", format=ResultFormat)


def result_to_files(result: mieco.Result) -> MiecoDifferentialDirectoryFormat:
    out = MiecoDifferentialDirectoryFormat()
    _convert.write_table(result.to_dict(), out.path / "differentials.tsv")
    result.save(str(out.path / "result.moxi"))
    return out


def files_to_result(files: MiecoDifferentialDirectoryFormat) -> mieco.Result:
    return mieco.read_result(str(files.path / "result.moxi"))


def files_to_frame(files: MiecoDifferentialDirectoryFormat) -> pd.DataFrame:
    return files_to_result(files).to_frame()


def files_to_metadata(files: MiecoDifferentialDirectoryFormat) -> qiime2.Metadata:
    return qiime2.Metadata(_convert.by_feature(files_to_result(files)))


def files_to_differential(files: MiecoDifferentialDirectoryFormat) -> DifferentialFormat:
    out = DifferentialFormat()
    qiime2.Metadata(_convert.to_differential(files_to_result(files))).save(str(out))
    return out


def to_differential(differentials: mieco.Result) -> pd.DataFrame:
    return _convert.to_differential(differentials)


def register(plugin):
    from q2_types.feature_data import Differential

    plugin.register_semantic_types(MiecoDifferential)
    plugin.register_formats(DifferentialsTsvFormat, ResultFormat, MiecoDifferentialDirectoryFormat)
    plugin.register_artifact_class(
        FeatureData[MiecoDifferential],
        directory_format=MiecoDifferentialDirectoryFormat,
        description="A differential abundance result of mieco's: every column, text included, and its other tables.",
    )
    for f in (result_to_files, files_to_result, files_to_frame, files_to_metadata, files_to_differential):
        plugin.register_transformer(f)
    plugin.methods.register_function(
        function=to_differential,
        inputs={"differentials": FeatureData[MiecoDifferential]},
        parameters={},
        outputs=[("differential", FeatureData[Differential])],
        input_descriptions={"differentials": "A differential abundance result of mieco's."},
        parameter_descriptions={},
        output_descriptions={"differential": "A row per feature, with the numbers of each covariate or group."},
        name="Differential abundance as QIIME 2's own type",
        description=(
            "The numbers of a differential abundance result, for actions that take FeatureData[Differential]: a row per feature, "
            "whose columns are named for the covariate (dietfibre: log_fc). Lost: the columns of text (why a feature has no "
            "test), the result's other tables, and its settings; true and false become 1 and 0."
        ),
    )
