# Licensed under a 3-clause BSD style license - see LICENSE.rst

import io

import numpy as np
import pytest

from astropy.io.votable.exceptions import W32, W33, W46, W63, W64
from astropy.io.votable.table import parse

pa = pytest.importorskip("pyarrow")


def votable(fields, data="", version="1.4"):
    return (
        f'<?xml version="1.0"?><VOTABLE version="{version}" '
        'xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE>'
        f"{fields}{data}</TABLE></RESOURCE></VOTABLE>"
    ).encode()


def from_tabledata(fields, cells):
    rows = "".join(f"<TR><TD>{cell}</TD></TR>" for cell in cells)
    data = f"<DATA><TABLEDATA>{rows}</TABLEDATA></DATA>"
    return parse(io.BytesIO(votable(fields, data)), invalid="mask").get_first_table()


def from_arrow(fields, arrow_table, verify="warn", version="1.4"):
    table = parse(
        io.BytesIO(votable(fields, version=version)), verify=verify
    ).get_first_table()
    table._match_fields(arrow_table.schema, None)
    table.array = table._array_from_arrow(arrow_table)
    return table


def assert_same(actual, expected):
    assert actual.dtype == expected.dtype
    for a, e in zip(actual.data.tolist(), expected.data.tolist()):
        np.testing.assert_equal(ma_filled(a), ma_filled(e))
    np.testing.assert_equal(actual.mask.tolist(), expected.mask.tolist())


def ma_filled(value):
    if isinstance(value, np.ma.MaskedArray):
        return value.filled(0 if value.dtype.kind != "U" else "").tolist()
    return value


@pytest.mark.parametrize(
    "field, cells, arrow_array",
    [
        ('datatype="int"', ["1", "", "3"], pa.array([1, None, 3], pa.int32())),
        (
            'datatype="unsignedByte"',
            ["1", "", "255"],
            pa.array([1, None, 255], pa.uint8()),
        ),
        ('datatype="double"', ["1.5", "", "NaN"], pa.array([1.5, None, float("nan")])),
        ('datatype="boolean"', ["T", "", "F"], pa.array([True, None, False])),
        ('datatype="char" arraysize="5"', ["ab", "abcde"], pa.array(["ab", "abcde"])),
        ('datatype="char" arraysize="*"', ["hello", "w"], pa.array(["hello", "w"])),
        ('datatype="unicodeChar" arraysize="*"', ["été"], pa.array(["été"])),
        (
            'datatype="double" arraysize="3"',
            ["1 2 3", "1 NaN 3"],
            pa.array([[1, 2, 3], [1, None, 3]], pa.list_(pa.float64(), 3)),
        ),
        (
            'datatype="short" arraysize="2x3"',
            ["1 2 3 4 5 6"],
            pa.array([[[1, 2], [3, 4], [5, 6]]], pa.list_(pa.list_(pa.int16(), 2), 3)),
        ),
        (
            'datatype="int" arraysize="*"',
            ["1 2", "3"],
            pa.array([[1, 2], [3]], pa.list_(pa.int32())),
        ),
        (
            'datatype="char" arraysize="3x2"',
            ["ab cd"],
            pa.array([["ab", "cd"]], pa.list_(pa.string(), 2)),
        ),
        (
            'datatype="char" arraysize="3x*"',
            ["ab cd ef"],
            pa.array([["ab", "cd", "ef"]], pa.list_(pa.string())),
        ),
    ],
)
def test_same_as_tabledata(field, cells, arrow_array):
    fields = f'<FIELD name="c" {field}/>'
    expected = from_tabledata(fields, cells).array
    actual = from_arrow(fields, pa.table({"c": arrow_array})).array
    assert actual.dtype == expected.dtype
    assert_same(actual["c"], expected["c"])


def test_nulls():
    fields = (
        '<FIELD name="s" datatype="char" arraysize="*"/>'
        '<FIELD name="a" datatype="double" arraysize="2"/>'
        '<FIELD name="v" datatype="int" arraysize="*"/>'
    )
    array = from_arrow(
        fields,
        pa.table(
            {
                "s": pa.array(["x", None]),
                "a": pa.array([[1, 2], None], pa.list_(pa.float64(), 2)),
                "v": pa.array([[1, None], None], pa.list_(pa.int32())),
            }
        ),
    ).array

    assert array.mask["s"].tolist() == [False, True]
    assert array.mask["a"].tolist() == [[False, False], [True, True]]
    assert array.mask["v"].tolist() == [False, True]
    assert array.data["v"][0].mask.tolist() == [False, True]


def test_sliced_and_chunked():
    fields = (
        '<FIELD name="a" datatype="double" arraysize="2"/>'
        '<FIELD name="v" datatype="int" arraysize="*"/>'
    )
    sliced = pa.table(
        {
            "a": pa.array([[0, 0], [1, 2], [3, 4]], pa.list_(pa.float64(), 2)),
            "v": pa.array([[0], [1, 2], [3]], pa.list_(pa.int32())),
        }
    ).slice(1)
    chunked = pa.concat_tables([sliced.slice(0, 1), sliced.slice(1)])

    for arrow_table in (sliced, chunked):
        array = from_arrow(fields, arrow_table).array
        assert array["a"].tolist() == [[1, 2], [3, 4]]
        assert [row.tolist() for row in array.data["v"]] == [[1, 2], [3]]


def test_empty():
    fields = (
        '<FIELD name="i" datatype="int"/>'
        '<FIELD name="a" datatype="double" arraysize="3"/>'
        '<FIELD name="v" datatype="int" arraysize="*"/>'
    )
    arrow_table = pa.table(
        {
            "i": pa.array([], pa.int32()),
            "a": pa.array([], pa.list_(pa.float64(), 3)),
            "v": pa.array([], pa.list_(pa.int32())),
        }
    )
    table = from_arrow(fields, arrow_table)
    assert len(table.array) == 0
    assert table.array.dtype == from_tabledata(fields, []).array.dtype


def test_names_are_ignored(recwarn):
    table = from_arrow('<FIELD name="ra" datatype="double"/>', pa.table({"x": [1.5]}))
    assert not recwarn.list
    assert table.array["ra"].tolist() == [1.5]


def test_field_corrected():
    fields = (
        '<FIELD name="flux" ID="flux_id" datatype="int" ucd="phot.flux" unit="Jy">'
        "<DESCRIPTION>Flux</DESCRIPTION></FIELD>"
    )
    with pytest.warns(W63, match='using datatype="double"'):
        table = from_arrow(fields, pa.table({"flux": [1.5, None]}))

    field = table.fields[0]
    assert (field.datatype, field.arraysize) == ("double", None)
    assert (field.ID, field.ucd, str(field.unit)) == ("flux_id", "phot.flux", "Jy")
    assert field.description == "Flux"
    assert table.array["flux_id"].tolist() == [1.5, None]


@pytest.mark.parametrize(
    "field, arrow_array, datatype, arraysize",
    [
        ('datatype="double"', pa.array([2**60]), "long", None),
        ('datatype="int"', pa.array([True]), "boolean", None),
        ('datatype="char" arraysize="*"', pa.array([1]), "long", None),
        ('datatype="int" arraysize="3"', pa.array([[1, 2]]), "long", "*"),
        ('datatype="char" arraysize="3x2"', pa.array([["a"]]), "char", "*"),
        ('datatype="double"', pa.array([1], pa.timestamp("s")), "char", "*"),
    ],
)
def test_corrections(field, arrow_array, datatype, arraysize):
    with pytest.warns(W63):
        table = from_arrow(f'<FIELD name="c" {field}/>', pa.table({"c": arrow_array}))
    assert (table.fields[0].datatype, table.fields[0].arraysize) == (
        datatype,
        arraysize,
    )


@pytest.mark.parametrize(
    "arrow_type", [pa.list_(pa.string()), pa.list_(pa.string(), 2)]
)
def test_corrected_string_lists_read_as_text(arrow_type):
    # Only the last arraysize dimension can be "*"
    # They are read as text instead
    arrow_array = pa.array([["a", "b"], ["c", "d"]], arrow_type)
    with pytest.warns(W63, match='using datatype="char" arraysize="\\*"'):
        table = from_arrow(
            '<FIELD name="c" datatype="int"/>', pa.table({"c": arrow_array})
        )
    assert table.array["c"].tolist() == ["['a', 'b']", "['c', 'd']"]


def test_column_count_mismatch():
    fields = '<FIELD name="a" datatype="int"/><FIELD name="b" datatype="int"/>'
    arrow_table = pa.table(
        {"x": [1.5], "y": ["s"], "z": pa.array([[1, 2]], pa.list_(pa.int64(), 2))}
    )
    with pytest.warns(W64, match="2 FIELDs but the Parquet data has 3 columns"):
        table = from_arrow(fields, arrow_table)

    assert [(f.name, f.datatype, f.arraysize) for f in table.fields] == [
        ("x", "double", None),
        ("y", "char", "*"),
        ("z", "long", "2"),
    ]
    assert table.array["z"].tolist() == [[1, 2]]


@pytest.mark.parametrize(
    "warning, columns", [(W63, {"a": [1.5]}), (W64, {"a": [1], "b": [2]})]
)
def test_verify_exception(warning, columns):
    with pytest.raises(warning):
        from_arrow(
            '<FIELD name="a" datatype="int"/>',
            pa.table(columns),
            verify="exception",
        )


def test_string_too_long():
    with pytest.warns(W46):
        table = from_arrow(
            '<FIELD name="s" datatype="char" arraysize="3"/>',
            pa.table({"s": ["abcdef", "ab"]}),
        )
    assert table.array["s"].tolist() == ["abc", "ab"]


@pytest.mark.parametrize(
    "arrow_array, first",
    [
        (pa.array([1, None], pa.timestamp("s")), "1970-01-01 00:00:01"),
        (pa.array([{"a": 1}, None]), "{'a': 1}"),
        (pa.array([[[1]], None], pa.list_(pa.list_(pa.int32()))), "[[1]]"),
        (pa.array([b"\xff", None]), "\ufffd"),
        (pa.array([["a", "b"], None], pa.list_(pa.string())), "['a', 'b']"),
        (pa.array([["a", "b"], None], pa.list_(pa.string(), 2)), "['a', 'b']"),
    ],
)
def test_text_columns(arrow_array, first):
    # VOTable 1.6 so that char is UTF-8 and the replacement character is valid.
    table = from_arrow(
        '<FIELD name="c" datatype="char" arraysize="*"/>',
        pa.table({"c": arrow_array}),
        version="1.6",
    )
    assert table.array["c"].tolist() == [first, None]


def test_uint64_too_large():
    with pytest.raises(ValueError, match="does not fit a VOTable long"):
        from_arrow(
            '<FIELD name="c" datatype="long"/>',
            pa.table({"c": pa.array([2**63], pa.uint64())}),
        )


@pytest.mark.parametrize("tabledata_format", ["tabledata", "binary2"])
def test_write_back(tabledata_format):
    fields = (
        '<FIELD name="i" datatype="int" unit="m"/>'
        '<FIELD name="s" datatype="char" arraysize="*"/>'
        '<FIELD name="a" datatype="double" arraysize="2"/>'
        '<FIELD name="v" datatype="int" arraysize="*"/>'
        '<FIELD name="t" datatype="char" arraysize="3x2"/>'
    )
    table = from_arrow(
        fields,
        pa.table(
            {
                "i": pa.array([1, None], pa.int32()),
                "s": ["a", "b"],
                "a": pa.array([[1, 2], [3, None]], pa.list_(pa.float64(), 2)),
                "v": pa.array([[1], [2, 3]], pa.list_(pa.int32())),
                "t": pa.array([["ab", "c"], ["d", "ef"]], pa.list_(pa.string(), 2)),
            }
        ),
    )
    assert table.to_table()["i"].unit == "m"

    out = io.BytesIO()
    table._votable.to_xml(out, tabledata_format=tabledata_format)
    out.seek(0)
    reread = parse(out, invalid="mask").get_first_table().array
    for name in table.array.dtype.names:
        assert_same(reread[name], table.array[name])


def test_values_null_masked():
    field = '<FIELD name="a" datatype="int"><VALUES null="-1"/></FIELD>'
    table = from_arrow(field, pa.table({"a": pa.array([1, -1], pa.int32())}))
    assert_same(table.array, from_tabledata(field, ["1", "-1"]).array)
    assert table.array["a"].mask.tolist() == [False, True]

    field = '<FIELD name="a" datatype="int" arraysize="2"><VALUES null="-1"/></FIELD>'
    arrow_array = pa.array([[1, -1], [2, 3]], pa.list_(pa.int32(), 2))
    table = from_arrow(field, pa.table({"a": arrow_array}))
    assert table.array["a"].mask.tolist() == [[False, True], [False, False]]


def test_column_count_mismatch_unique_ids():
    fields = '<FIELD name="a" datatype="int"/>'
    arrow_table = pa.table([[1], [2], [3]], names=["x", "x", "y"])
    with pytest.warns(W64), pytest.warns(W32), pytest.warns(W33):
        table = from_arrow(fields, arrow_table)
    assert table.array.dtype.names == ("x", "x_2", "y")
    names = table.to_table(use_names_over_ids=True).colnames
    assert len(set(names)) == 3
