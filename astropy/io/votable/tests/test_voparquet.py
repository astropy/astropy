# Licensed under a 3-clause BSD style license - see LICENSE.rst

import io

import numpy as np
import pytest

from astropy.io.votable import is_voparquet, parse_voparquet
from astropy.io.votable.exceptions import W32, W33, W37, W42, W46, W63, W64
from astropy.io.votable.table import parse

pa = pytest.importorskip("pyarrow")
pq = pytest.importorskip("pyarrow.parquet")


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


DATALINK_RESPONSE = """<?xml version="1.0" encoding="utf-8"?>
<VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">
  <RESOURCE type="results">
    <INFO name="QUERY_STATUS" value="OK"/>
    <COOSYS ID="icrs" system="ICRS"/>
    <TABLE>
      <FIELD name="obs_id" ID="obs_id" datatype="char" arraysize="*"/>
      <FIELD name="ra" datatype="double" unit="deg" ref="icrs"/>
      <GROUP name="pos"><FIELDref ref="obs_id"/></GROUP>
    </TABLE>
    <INFO name="QUERY_STATUS" value="OVERFLOW"/>
  </RESOURCE>
  <RESOURCE type="meta" utype="adhoc:service">
    <PARAM name="accessURL" datatype="char" arraysize="*" value="https://example.org/dl"/>
    <GROUP name="inputParams">
      <PARAM name="ID" datatype="char" arraysize="*" value="" ref="obs_id"/>
    </GROUP>
  </RESOURCE>
</VOTABLE>"""


def write_voparquet(path, arrow_table, content, version=b"1.0"):
    metadata = {b"IVOA.VOTable-Parquet.content": content.encode()}
    if version is not None:
        metadata[b"IVOA.VOTable-Parquet.version"] = version
    pq.write_table(arrow_table.replace_schema_metadata(metadata), path)
    return path


@pytest.fixture
def datalink_file(tmp_path):
    arrow_table = pa.table({"obs_id": ["a", "b"], "ra": [10.0, None]})
    return write_voparquet(tmp_path / "dl.parquet", arrow_table, DATALINK_RESPONSE)


def test_parse_voparquet_keeps_document(datalink_file):
    votable = parse_voparquet(datalink_file, verify="exception")
    results, meta = votable.resources

    assert [info.value for info in results.infos] == ["OK", "OVERFLOW"]
    assert (meta.type, meta.utype) == ("meta", "adhoc:service")
    assert meta.groups[0].entries[0].ref == "obs_id"

    table = results.tables[0]
    assert table.get_field_by_id("obs_id") is table.fields[0]
    assert table.fields[1].ref == "icrs"
    assert str(table.fields[1].unit) == "deg"
    assert table.array["obs_id"].tolist() == ["a", "b"]
    assert table.array["ra"].tolist() == [10.0, None]


def test_parse_voparquet_file_object(datalink_file):
    with open(datalink_file, "rb") as f:
        table = parse_voparquet(f).get_first_table()
    assert len(table.array) == 2


@pytest.mark.parametrize("columns", [["ra"], [1], "ra", 1])
def test_parse_voparquet_columns(datalink_file, columns):
    table = parse_voparquet(datalink_file, columns=columns).get_first_table()
    assert table.array.dtype.names == ("ra",)
    assert table.array["ra"].tolist() == [10.0, None]


def test_parse_voparquet_no_columns_reads_all(datalink_file):
    table = parse_voparquet(datalink_file, columns=[]).get_first_table()
    assert table.array.dtype.names == ("obs_id", "ra")


def test_parse_voparquet_bad_columns(datalink_file):
    with pytest.raises(ValueError, match="not found"):
        parse_voparquet(datalink_file, columns=["dec"])
    with pytest.raises(ValueError, match="out of range"):
        parse_voparquet(datalink_file, columns=[5])
    with pytest.raises(TypeError, match="Invalid columns list"):
        parse_voparquet(datalink_file, columns=[1.5])


def test_parse_voparquet_columns_count_mismatch(tmp_path):
    content = votable('<FIELD ID="a" name="a" datatype="long"/>').decode()
    path = write_voparquet(
        tmp_path / "w64.parquet", pa.table({"x": [1], "y": [2]}), content
    )
    with pytest.raises(ValueError, match="Cannot select columns"):
        parse_voparquet(path, columns=["a"])


def test_parse_voparquet_repeated_parquet_names(tmp_path):
    content = votable(
        '<FIELD ID="a" name="a" datatype="long"/><FIELD ID="b" name="b" datatype="long"/>'
    ).decode()
    arrow_table = pa.table([[1], [2]], names=["x", "x"])
    path = write_voparquet(tmp_path / "dup.parquet", arrow_table, content)

    assert parse_voparquet(path, columns=["b"]).get_first_table().array[
        "b"
    ].tolist() == [2]
    assert parse_voparquet(path).get_first_table().array["b"].tolist() == [2]


def test_parse_voparquet_not_voparquet(tmp_path):
    path = tmp_path / "plain.parquet"
    pq.write_table(pa.table({"a": [1]}), path)
    assert not is_voparquet(path)
    with pytest.raises(ValueError, match="plain.parquet is not a VOParquet file"):
        parse_voparquet(path)
    with pytest.raises(ValueError, match="^source is not a VOParquet file"):
        with open(path, "rb") as f:
            parse_voparquet(f)


@pytest.mark.parametrize(
    "version, message",
    [(b"2.0", "version '2.0' is not supported"), (None, "has no IVOA.VOTable")],
)
def test_parse_voparquet_version(tmp_path, version, message):
    path = write_voparquet(
        tmp_path / "v.parquet",
        pa.table({"obs_id": ["a"], "ra": [1.0]}),
        DATALINK_RESPONSE,
        version=version,
    )
    with pytest.warns(UserWarning, match=message):
        parse_voparquet(path)


def test_parse_voparquet_repeated_columns(datalink_file):
    table = parse_voparquet(
        datalink_file, columns=["ra", "obs_id", "ra"]
    ).get_first_table()
    assert table.array.dtype.names == ("obs_id", "ra")
    assert table.array["obs_id"].tolist() == ["a", "b"]


def test_parse_voparquet_no_table(tmp_path):
    content = votable("").decode().replace("<TABLE></TABLE>", "")
    path = write_voparquet(tmp_path / "t.parquet", pa.table({"a": [1]}), content)
    with pytest.raises(ValueError, match="has no TABLE"):
        parse_voparquet(path)


def test_parse_voparquet_old_astropy_file(tmp_path):
    # Built the way the old writer did it, ns0: prefixes included.
    from xml.etree import ElementTree

    ns = "{http://www.ivoa.net/xml/VOTable/v1.3}"
    root = ElementTree.fromstring(
        votable('<FIELD name="a" datatype="long"/>', "<DATA><TABLEDATA/></DATA>")
    )
    table = root.find(f"{ns}RESOURCE").find(f"{ns}TABLE")
    table.remove(table.find(f"{ns}DATA"))
    ElementTree.SubElement(table, f"{ns}PARQUET", type="Parquet-local-XML")
    content = ElementTree.tostring(root, encoding="unicode", xml_declaration=True)
    assert "<ns0:PARQUET" in content

    path = write_voparquet(tmp_path / "old.parquet", pa.table({"a": [1]}), content)
    with pytest.warns(W42):
        table = parse_voparquet(path, verify="warn").get_first_table()
    assert table.array["a"].tolist() == [1]


def test_parse_voparquet_parquet_element_removed(tmp_path):
    # What older astropy wrote, with the PARQUET element ElementTree added.
    content = (
        "<?xml version='1.0' encoding='utf-8'?>\n"
        '<ns0:VOTABLE xmlns:ns0="http://www.ivoa.net/xml/VOTable/v1.3" '
        'version="1.3"><ns0:RESOURCE><ns0:TABLE>'
        '<ns0:FIELD name="a" datatype="long" />'
        '<ns0:PARQUET type="Parquet-local-XML" />'
        "</ns0:TABLE></ns0:RESOURCE></ns0:VOTABLE>"
    )
    path = write_voparquet(tmp_path / "old.parquet", pa.table({"a": [1]}), content)
    with pytest.warns(W42) as record:
        table = parse_voparquet(path, verify="warn").get_first_table()
    assert all(isinstance(w.message, W42) for w in record)
    assert table.array["a"].tolist() == [1]


def test_is_voparquet(datalink_file, tmp_path):
    assert is_voparquet(datalink_file)
    assert is_voparquet(str(datalink_file))

    text = tmp_path / "x.xml"
    text.write_bytes(DATALINK_RESPONSE.encode())
    assert not is_voparquet(text)

    with open(datalink_file, "rb") as f:
        f.seek(4)
        assert is_voparquet(f)
        assert f.tell() == 4


def test_is_voparquet_not_seekable(datalink_file):
    class Stream(io.RawIOBase):
        def readable(self):
            return True

        def tell(self):
            raise io.UnsupportedOperation("tell")

    assert not is_voparquet(Stream())


def remote_votable(tmp_path, fields, arrow_table, encoding=None):
    out = io.BytesIO()
    pq.write_table(arrow_table, out)
    content = out.getvalue()
    if encoding == "gzip":
        import gzip

        content = gzip.compress(content)
    elif encoding == "base64":
        import base64

        content = base64.b64encode(content)
    (tmp_path / "data.parquet").write_bytes(content)

    stream = '<STREAM href="file:data.parquet"'
    if encoding:
        stream += f' encoding="{encoding}"'
    data = f'<DATA><PARQUET type="VOTable-remote-file">{stream}/></PARQUET></DATA>'
    filename = tmp_path / "table.xml"
    filename.write_bytes(votable(fields, data))
    return str(filename)


@pytest.mark.parametrize("encoding", [None, "gzip", "base64"])
def test_remote_parquet_columns(tmp_path, encoding):
    fields = '<FIELD ID="a" name="a" datatype="int"/><FIELD ID="b" name="b" datatype="double"/>'
    arrow_table = pa.table(
        {"a": pa.array([1, None], pa.int32()), "b": pa.array([0.5, 1.5])}
    )
    filename = remote_votable(tmp_path, fields, arrow_table, encoding)

    array = parse(filename).get_first_table().array
    assert array["a"].mask.tolist() == [False, True]
    assert array["b"].tolist() == [0.5, 1.5]

    array = parse(filename, columns=["b"]).get_first_table().array
    assert array.dtype.names == ("b",)
    assert array["b"].tolist() == [0.5, 1.5]


def test_remote_parquet_unknown_encoding(tmp_path):
    fields = '<FIELD ID="a" name="a" datatype="int"/>'
    filename = remote_votable(tmp_path, fields, pa.table({"a": [1]}), "bzip2")
    with pytest.raises(NotImplementedError, match="Unknown encoding type 'bzip2'"):
        parse(filename)


def test_remote_parquet_unreachable(tmp_path, monkeypatch):
    import urllib.error
    import urllib.request

    def urlopen(url):
        raise urllib.error.URLError("no network")

    monkeypatch.setattr(urllib.request, "urlopen", urlopen)
    fields = '<FIELD ID="a" name="a" datatype="int"/>'
    data = (
        '<DATA><PARQUET type="VOTable-remote-file">'
        '<STREAM href="https://example.org/data.parquet"/></PARQUET></DATA>'
    )
    filename = tmp_path / "table.xml"
    filename.write_bytes(votable(fields, data))
    with pytest.raises(urllib.error.URLError, match="no network"):
        parse(str(filename))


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


@pytest.mark.parametrize("attrs", ['type="unknown"', ""])
def test_remote_parquet_bad_type(tmp_path, attrs):
    fields = '<FIELD ID="a" name="a" datatype="long"/>'
    data = (
        f'<DATA><PARQUET {attrs}><STREAM href="file:missing.parquet"/></PARQUET></DATA>'
    )
    filename = tmp_path / "table.xml"
    filename.write_bytes(votable(fields, data))
    with pytest.warns(W37, match="PARQUET type="):
        table = parse(str(filename), verify="warn").get_first_table()
    assert len(table.array) == 0
