# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

"""What Python gives the core comes back the same: .echo returns a copy of its arguments."""

import struct

import numpy as np
import pytest

import mieco
from mieco import NA, Node, is_na
from mieco._node import NA_BITS, NA_INT


def echo(x):
    """The node of `x`, and what the core makes of it."""
    from mieco._convert import node

    out = mieco.call(".echo", x=x)
    assert out.names == ["x"]
    given, back = node(x), out["x"].node
    assert back == given
    return back


def bits(x):
    return np.asarray(x, np.float64).view(np.uint64).tolist()


def int32(*values):
    return np.array(values, np.int32)


def text(*values):
    return Node("string", list(values))


NAMES = {"names": text("a", None)}
NODES = {
    "null": Node("null"),
    "logical": Node("logical", int32(0, 1, NA_INT)),
    "integer": Node("integer", int32(0, -5, 2**31 - 1, NA_INT)),
    "double": Node("double", np.array([0.1, -0.0, np.inf, -np.inf, 5e-324, NA, np.nan, -np.nan])),
    "string": text("a", None, "", "NA", "café 中 🦠", '"\\/\n\t\x01\x7f'),
    "list": Node("list", [Node("null"), text("a"), Node("list", [Node("double", np.array([NA]))])]),
    "names": Node("double", np.array([1.0, 2.0]), NAMES),
    "matrix": Node(
        "integer",
        np.arange(6, dtype=np.int32),
        {"dim": Node("integer", int32(2, 3)), "dimnames": Node("list", [Node("null"), text("a", "b", "c")])},
    ),
    "axes": Node(
        "double",
        np.array([1.5]),
        {"dim": Node("integer", int32(1, 1)), "dimnames": Node("list", [text("r"), text("c")], {"names": text("row", "col")})},
    ),
    "factor": Node("integer", int32(1, NA_INT, 2), {"levels": text("x", "y"), "class": text("factor")}),
    "frame": Node(
        "list",
        [Node("double", np.array([1.0, NA])), Node("integer", int32(2, 1), {"levels": text("u", "v"), "class": text("factor")})],
        {"names": text("n", "f"), "class": text("data.frame"), "row.names": text("r1", "r2")},
    ),
    "numbered frame": Node(
        "list",
        [Node("logical", int32(1, NA_INT))],
        {"names": text("l"), "class": text("data.frame"), "row.names": Node("integer", int32(1, 2))},
    ),
    "dist": Node(
        "double",
        np.array([0.5, NA, np.nan]),
        {
            "Size": Node("integer", int32(3)),
            "Labels": text("a", "b", "c"),
            "Diag": Node("logical", int32(0)),
            "class": text("mieco", "dist"),
        },
    ),
    "formula": Node("formula", ["y ~ x + `Body Site`"], {"class": text("formula")}),
    "language": Node("language", ["f(x, n = 2)"]),
    "attributes of attributes": Node(
        "double", np.array([1.0]), {"extra": Node("list", [text("b")], {"names": text("n"), "note": text(None)})}
    ),
    "no logicals": Node("logical", int32()),
    "no integers": Node("integer", int32()),
    "no doubles": Node("double", np.empty(0)),
    "no strings": text(),
    "no elements": Node("list", []),
    "no elements, with names": Node("list", [], {"names": text()}),
    "no rows": Node("double", np.empty(0), {"dim": Node("integer", int32(0, 3))}),
}


@pytest.mark.parametrize("name", NODES)
def test_every_node(name):
    x = NODES[name]
    back = echo(x)
    assert back is not x
    assert list(back.attrs) == list(x.attrs)  # in their order
    # Inside a list too, and as a result given back.
    assert echo([x, {"deeper": x}]).values[0] == x
    assert echo(mieco.Result(x)) == x


def test_na_is_not_nan():
    # The signalling bits of R's own NA survive, and so does the sign of a NaN.
    x = np.array([NA, np.nan, -np.nan, 1.0])
    back = echo(x).values
    assert bits(back) == bits(x)
    assert bits(back)[0] == NA_BITS == struct.unpack("<Q", struct.pack("<d", NA))[0]
    assert is_na(back).tolist() == [True, False, False, False]
    # R's own arithmetic sets one more bit, and it is still NA.
    with np.errstate(invalid="ignore"):
        assert is_na(np.array([NA]) + 1).tolist() == [True]
    assert is_na(NA) is True and is_na(float("nan")) is False and is_na(None) is True
    assert Node("double", np.array([NA])) != Node("double", np.array([np.nan]))
    assert Node("double", np.array([0.0])) != Node("double", np.array([-0.0]))


def test_plain_values():
    def one(x):
        back = echo(x)
        return back.type, back.values if isinstance(back.values, list) else back.values.tolist()

    assert one(True) == ("logical", [1])
    assert one(3) == ("integer", [3])
    assert one(3.0) == ("double", [3.0])
    assert one("é") == ("string", ["é"])
    assert one(np.float32(0.5)) == ("double", [0.5])
    assert one(np.int64(7)) == ("integer", [7])
    assert one(np.bool_(False)) == ("logical", [0])
    assert one([1, 2, None]) == ("integer", [1, 2, NA_INT])
    assert one([1, 2.5]) == ("double", [1.0, 2.5])
    assert one(("a", None)) == ("string", ["a", None])
    assert one([None]) == ("logical", [NA_INT])
    assert is_na(echo([1.5, None]).values).tolist() == [False, True]
    assert echo(None).type == "null"
    assert echo([]).type == "list"
    # Of several kinds: a list, element by element.
    assert [v.type for v in echo([1, "a", None, [1.5]]).values] == ["integer", "string", "null", "double"]
    assert echo({"a": 1, "b": {"c": "x"}}).get("b").names == ["c"]


@pytest.mark.parametrize("dtype", ["i1", "u1", "i2", "u2", "i4", "u4", "i8", "u8", ">i4", ">i8"])
def test_integer_arrays(dtype):
    x = np.array([[0, 1, 2], [100, 4, 5]], dtype)
    back = echo(x)
    assert back.type == "integer" and back.dim == (2, 3)
    assert back.values.tolist() == [0, 100, 1, 4, 2, 5]
    assert mieco.call(".echo", x=x)["x"].values.tolist() == x.tolist()


@pytest.mark.parametrize("dtype", ["f2", "f4", "f8", ">f8"])
def test_float_arrays(dtype):
    x = np.array([0.5, -0.0, np.inf, np.nan], dtype)
    assert echo(x).type == "double"
    np.testing.assert_array_equal(mieco.call(".echo", x=x)["x"].values, x.astype(float))


def test_other_arrays():
    assert echo(np.array([[True, False]])).type == "logical"
    assert echo(np.array(["a", "bc"])).values == ["a", "bc"]
    assert echo(np.array([["a", "b"], ["c", None]], object)).values == ["a", "c", "b", None]
    assert echo(np.array(["a", np.nan], object)).values == ["a", None]
    assert echo(np.array(5)).values.tolist() == [5]
    assert echo(np.arange(8).reshape(2, 2, 2)).dim == (2, 2, 2)
    assert echo(np.empty((0, 3))).dim == (0, 3)
    # With gaps, backwards, and not aligned.
    x = np.arange(24.0).reshape(4, 6)
    for y in (x[::2], x[:, 1:4], x[::-1], x.T[1:, ::3], np.frombuffer(b"\0" + x.tobytes(), offset=1)):
        np.testing.assert_array_equal(mieco.call(".echo", x=y)["x"].values, y)


def test_masked_arrays():
    x = np.ma.MaskedArray([1, 2, 3], [False, True, False])
    back = mieco.call(".echo", x=x)["x"].values
    assert isinstance(back, np.ma.MaskedArray) and back.tolist() == [1, None, 3]
    assert echo(back).values.tolist() == [1, NA_INT, 3]
    back = mieco.call(".echo", x=np.ma.MaskedArray([True, False], [False, True]))["x"].values
    assert back.dtype == bool and back.tolist() == [True, None]
    assert is_na(echo(np.ma.MaskedArray([1.5, 2.5], [True, False])).values).tolist() == [True, False]
    # A value too large does no harm where it is masked.
    assert echo(np.ma.MaskedArray([1, 2**40], [False, True])).values.tolist() == [1, NA_INT]


def test_what_no_node_holds():
    def refused(x, words):
        with pytest.raises(mieco.InputError, match=words) as e:
            mieco.call(".echo", x=x)
        assert e.value.arg == "x"

    refused(2**31, "beyond the 32 bits")
    refused(-(2**31), "beyond the 32 bits")  # R's NA
    refused([1, 2**40], "beyond the 32 bits")
    refused(np.array([1, 2**31]), "2147483648 is beyond")
    refused(np.array([2**63], "u8"), "beyond the 32 bits")
    refused(np.array([1j]), "complex")
    refused(np.array(["2026-01-01"], "M8[D]"), "datetime64")
    refused(np.array([b"a"]), "can't be given")
    refused(object(), "object can't be given")
    refused({1: 2}, "must be text, not 1")
    refused(np.array([1, "a"], object), "can't be mixed")
    refused([1, {1}], "set can't be given")
    if np.dtype(np.longdouble).itemsize > 8:
        refused(np.array([1], np.longdouble), "up to 64 bits")
    with pytest.raises(ValueError, match="null"):
        mieco.call(".echo", x="a\0b")
    with pytest.raises(UnicodeEncodeError):
        mieco.call(".echo", x="\ud800")


def test_nothing_is_copied_on_the_way_in():
    from mieco._convert import node

    f = np.asfortranarray(np.arange(6.0).reshape(2, 3))
    v = np.arange(5, dtype=np.int32)
    for x in (f, v, np.arange(3.0)):
        x.setflags(write=False)  # (The core doesn't write to it either.)
        assert np.shares_memory(node(x).values, x)
        echo(x)
    assert not np.shares_memory(node(np.arange(3)).values, v)


def test_nested_too_deeply():
    x = []
    for _ in range(100000):
        x = [x]
    with pytest.raises(RecursionError):
        mieco.call(".echo", x=x)


def test_pandas():
    pd = pytest.importorskip("pandas")
    df = pd.DataFrame(
        {
            "count": [1, 2, 3],
            "ph": [6.5, np.nan, 7.0],
            "site": ["gut", None, "skin"],
            "used": [True, False, True],
            "day": pd.array([1, None, 3], "Int64"),
            "dead": pd.array([True, None, False], "boolean"),
            "dose": pd.Categorical(["lo", None, "hi"], ["lo", "hi"], ordered=True),
            "year": pd.Categorical([2025, 2024, 2025]),
            "mixed": np.array([1, None, 2.5], object),
            "none": pd.array([None, None, None], "string"),
        },
        index=["s1", "s2", "s3"],
    )
    back = echo(df)
    assert back.classes == ["data.frame"] and back.names == list(df) and back.row_names == ["s1", "s2", "s3"]
    assert [v.type for v in back.values] == "integer double string logical integer logical integer integer double string".split()
    assert is_na(back.get("ph").values).tolist() == [False, True, False]  # pandas' NaN means missing
    assert back.get("dose").classes == ["ordered", "factor"]
    assert back.get("year").strings("levels") == ["2024", "2025"] and back.get("year").values.tolist() == [2, 1, 2]

    # There and back, with pandas' types for what can be missing.
    out = mieco.call(".echo", x=df)["x"].to_frame()
    assert list(out.index) == list(df.index)
    assert out["day"].tolist()[0] == 1 and out["day"].isna().tolist() == [False, True, False]
    assert out["dead"].isna().tolist() == [False, True, False]
    assert out["dose"].cat.ordered and out["dose"].tolist() == df["dose"].tolist()
    assert out["site"].tolist()[0] == "gut" and out["site"].isna().tolist() == [False, True, False]
    assert echo(out) == back

    assert echo(df.reset_index(drop=True)).row_names == 3
    s = echo(df["count"])
    assert s.names == ["s1", "s2", "s3"] and s.values.tolist() == [1, 2, 3]
    assert echo(pd.DataFrame()).values == []

    def refused(x, words):
        with pytest.raises(mieco.InputError, match=words):
            mieco.call(".echo", x=x)

    when = echo(pd.Series(pd.to_datetime(["1970-01-02", None, "2024-02-29"])))
    assert when.classes == ["Date"] and when.values.tolist()[::2] == [1, 19782] and mieco.is_na(when.values).tolist() == [False, True, False]
    refused(pd.DataFrame({"when": pd.to_datetime(["2026-01-01 10:00"])}), "'when'.*times of day")
    refused(pd.DataFrame({"when": pd.to_timedelta(["1 day"])}), "'when'.*timedelta64")
    refused(pd.DataFrame([[1, 2]], columns=["a", "a"]), "two columns")
    refused(pd.DataFrame({"a": [1, 2]}, index=["x", "x"]), "two rows")


def test_scipy():
    sp = pytest.importorskip("scipy.sparse")
    from mieco._convert import node

    x = np.array([[0, 1.5, 0], [2, 0, 3]])
    for make in (sp.csc_matrix, sp.csr_matrix, sp.csc_array, sp.csr_array, sp.coo_array):
        n = echo(make(x))
        assert n.classes == ["dgCMatrix"] and n.names == ["i", "p", "Dim", "Dimnames", "x"]
        assert n.get("Dim").values.tolist() == [2, 3]
        assert n.get("p").values.tolist() == [0, 1, 2, 3] and n.get("i").values.tolist() == [1, 0, 1]
        assert n.get("x").values.tolist() == [2, 1.5, 3]
    m = sp.csc_array(x)
    assert np.shares_memory(node(m).get("x").values, m.data)
    assert node(sp.csc_array(x.astype(np.int64))).get("x").type == "double"
    # Cells given twice are added, in a copy.
    twice = sp.csc_array((np.array([1.0, 2.0]), np.array([0, 0]), np.array([0, 2])), (1, 1))
    assert node(twice).get("x").values.tolist() == [3] and twice.data.tolist() == [1, 2]
