# Licensed under a 3-clause BSD style license - see LICENSE.rst

import io

# THIRD-PARTY
import numpy as np
import pytest
from numpy.testing import assert_array_equal

# LOCAL
from astropy.io.votable import converters, exceptions, tree
from astropy.io.votable.table import parse, parse_single_table
from astropy.utils.data import get_pkg_data_filename


def test_invalid_arraysize():
    with pytest.raises(exceptions.E13):
        field = tree.Field(None, name="broken", datatype="char", arraysize="foo")
        converters.get_converter(field)


def test_oversize_char():
    config = {"verify": "exception"}
    with pytest.warns(exceptions.W47) as w:
        field = tree.Field(None, name="c", datatype="char", config=config)
        c = converters.get_converter(field, config=config)
    assert len(w) == 1

    with pytest.warns(exceptions.W46) as w:
        c.parse("XXX")
    assert len(w) == 1


def test_char_mask():
    config = {"verify": "exception"}
    field = tree.Field(None, name="c", arraysize="1", datatype="char", config=config)
    c = converters.get_converter(field, config=config)
    assert c.output("Foo", True) == ""


def test_oversize_unicode():
    config = {"verify": "exception"}
    with pytest.warns(exceptions.W46) as w:
        field = tree.Field(
            None, name="c2", datatype="unicodeChar", arraysize="1", config=config
        )
        c = converters.get_converter(field, config=config)
        c.parse("XXX")
    assert len(w) == 1


def test_bounded_variable_size_unicode():
    # regression test for #18075
    field = tree.Field(None, name="unicode", datatype="unicodeChar", arraysize="20*")
    unicode_converter = converters.get_converter(field)
    assert unicode_converter.parse("XXX") == ("XXX", False)


def test_unicode_mask():
    config = {"verify": "exception"}
    field = tree.Field(
        None, name="c", arraysize="1", datatype="unicodeChar", config=config
    )
    c = converters.get_converter(field, config=config)
    assert c.output("Foo", True) == ""


def test_unicode_as_char():
    config = {"verify": "exception"}
    field = tree.Field(
        None, name="unicode_in_char", datatype="char", arraysize="*", config=config
    )
    c = converters.get_converter(field, config=config)

    # Test parsing.
    c.parse("XYZ")  # ASCII succeeds
    with pytest.warns(
        exceptions.W55,
        match=(
            r'FIELD \(unicode_in_char\) has datatype="char" but contains non-ASCII'
            r" value"
        ),
    ):
        c.parse("zła")  # non-ASCII

    # Test output.
    c.output("XYZ", False)  # ASCII str succeeds
    c.output(b"XYZ", False)  # ASCII bytes succeeds
    value = "zła"
    value_bytes = value.encode("utf-8")
    with pytest.raises(exceptions.E24, match=r"E24: Attempt to write non-ASCII value"):
        c.output(value, False)  # non-ASCII str raises
    with pytest.raises(exceptions.E24, match=r"E24: Attempt to write non-ASCII value"):
        c.output(value_bytes, False)  # non-ASCII bytes raises

    field = tree.Field(
        None, name="unicode_in_char", datatype="char", arraysize="*", config={}
    )
    c = converters.get_converter(field, config={})
    with pytest.warns(exceptions.E24, match=r"E24: Attempt to write non-ASCII value"):
        c.output(value, False)
    with pytest.warns(exceptions.E24, match=r"E24: Attempt to write non-ASCII value"):
        c.output(value_bytes, False)


def test_unicode_as_char_binary():
    config = {"verify": "exception"}

    field = tree.Field(
        None, name="unicode_in_char", datatype="char", arraysize="*", config=config
    )
    c = converters.get_converter(field, config=config)
    c._binoutput_var("abc", False)  # ASCII succeeds
    with pytest.raises(exceptions.E24, match=r"E24: Attempt to write non-ASCII value"):
        c._binoutput_var("zła", False)

    field = tree.Field(
        None, name="unicode_in_char", datatype="char", arraysize="3", config=config
    )
    c = converters.get_converter(field, config=config)
    c._binoutput_fixed("xyz", False)
    with pytest.raises(exceptions.E24, match=r"E24: Attempt to write non-ASCII value"):
        c._binoutput_fixed("zła", False)


def test_utf8_char_parse_counts_bytes():
    config = {"version_1_6_or_later": True}
    field = tree.Field(None, name="c", datatype="char", arraysize="4", config=config)
    c = converters.get_converter(field, config=config)
    # "ΛCDM" is 4 characters but 5 UTF-8 bytes
    with pytest.warns(exceptions.W46):
        c.parse("ΛCDM")


def test_unicodechar_parse_counts_utf16_units():
    """
    parse() of "𝜆_obs" for a unicodeChar arraysize="5" field warns W46: it is
    5 characters, but 𝜆 takes 2 UTF-16 code units.
    """
    field = tree.Field(None, name="c", datatype="unicodeChar", arraysize="5")
    c = converters.get_converter(field)

    with pytest.warns(exceptions.W46):
        c.parse("𝜆_obs")


def test_char_binoutput_fixed_masked_and_bytes():
    field = tree.Field(None, name="c", datatype="char", arraysize="3", config={})
    c = converters.get_converter(field, config={})
    assert c._binoutput_fixed(None, False) == b"\0\0\0"
    assert c._binoutput_fixed(b"ab", False) == b"ab\0"


def test_unicodechar_without_config():
    field = tree.Field(None, name="u", datatype="unicodeChar", arraysize="*")
    c = converters.UnicodeChar(field)
    assert c._config == {}


def test_wrong_number_of_elements():
    config = {"verify": "exception"}
    field = tree.Field(None, name="c", datatype="int", arraysize="2x3*", config=config)
    c = converters.get_converter(field, config=config)
    with pytest.raises(exceptions.E02):
        c.parse("2 3 4 5 6")


def test_float_mask():
    config = {"verify": "exception"}
    field = tree.Field(None, name="c", datatype="float", config=config)
    c = converters.get_converter(field, config=config)
    assert c.parse("") == (c.null, True)
    with pytest.raises(ValueError):
        c.parse("null")


def test_float_mask_permissive():
    config = {"verify": "ignore"}
    field = tree.Field(None, name="c", datatype="float", config=config)

    # config needs to be also passed into parse() to work.
    # https://github.com/astropy/astropy/issues/8775
    c = converters.get_converter(field, config=config)
    assert c.parse("null", config=config) == (c.null, True)


def test_float_mask_empty_permissive():
    """
    Test that the float converter's parse with verify="ignore", given an empty
    string, returns the null value masked.
    """
    config = {"verify": "ignore"}
    field = tree.Field(None, name="c", datatype="float", config=config)
    c = converters.get_converter(field, config=config)
    assert c.parse("", config=config) == (c.null, True)


def test_double_parse_zero_number():
    """
    Test that the double converter's parse, given the number 0.0 rather than
    a string, returns 0.0 unmasked.  MIN and MAX values reach parse this way.
    """
    field = tree.Field(None, name="c", datatype="double")
    c = converters.get_converter(field)
    assert c.parse(0.0) == (0.0, False)


def test_float_parse_null_value():
    """
    Test that the float converter's parse, given "-999.9" on a field whose
    null is -999.9, returns -999.9 masked.  -999.9 is not exact in float32.
    """
    field = tree.Field(None, name="c", datatype="float")
    field.values.null = "-999.9"
    c = converters.get_converter(field)
    assert c.parse("-999.9") == (-999.9, True)


def test_double_array():
    config = {"verify": "exception", "version_1_3_or_later": True}
    field = tree.Field(None, name="c", datatype="double", arraysize="3", config=config)
    data = (1.0, 2.0, 3.0)
    c = converters.get_converter(field, config=config)
    assert c.output(1.0, False) == "1"
    assert c.output(1.0, [False, False]) == "1"
    assert c.output(data, False) == "1 2 3"
    assert c.output(data, [False, False, False]) == "1 2 3"
    assert c.output(data, [False, False, True]) == "1 2 NaN"
    assert c.output(data, [False, False]) == "1 2"

    a = c.parse("1 2 3", config=config)
    assert_array_equal(a[0], data)
    assert_array_equal(a[1], False)

    with pytest.raises(exceptions.E02):
        c.parse("1", config=config)

    with pytest.raises(AttributeError), pytest.warns(exceptions.E02):
        c.parse("1")

    with pytest.raises(exceptions.E02):
        c.parse("2 3 4 5 6", config=config)

    with pytest.warns(exceptions.E02):
        a = c.parse("2 3 4 5 6")

    assert_array_equal(a[0], [2, 3, 4])
    assert_array_equal(a[1], False)


def test_complex_array_vararray():
    config = {"verify": "exception"}
    field = tree.Field(
        None, name="c", datatype="floatComplex", arraysize="2x3*", config=config
    )
    c = converters.get_converter(field, config=config)
    with pytest.raises(exceptions.E02):
        c.parse("2 3 4 5 6")


def test_complex_array_vararray2():
    config = {"verify": "exception"}
    field = tree.Field(
        None, name="c", datatype="floatComplex", arraysize="2x3*", config=config
    )
    c = converters.get_converter(field, config=config)
    x = c.parse("")
    assert len(x[0]) == 0


def test_complex_array_vararray3():
    config = {"verify": "exception"}
    field = tree.Field(
        None, name="c", datatype="doubleComplex", arraysize="2x3*", config=config
    )
    c = converters.get_converter(field, config=config)
    x = c.parse("1 2 3 4 5 6 7 8 9 10 11 12")
    assert len(x) == 2
    assert np.all(x[0][0][0] == complex(1, 2))


def test_complex_vararray():
    config = {"verify": "exception"}
    field = tree.Field(
        None, name="c", datatype="doubleComplex", arraysize="*", config=config
    )
    c = converters.get_converter(field, config=config)
    x = c.parse("1 2 3 4")
    assert len(x) == 2
    assert x[0][0] == complex(1, 2)


def test_complex():
    config = {"verify": "exception"}
    field = tree.Field(None, name="c", datatype="doubleComplex", config=config)
    c = converters.get_converter(field, config=config)
    with pytest.raises(exceptions.E03):
        c.parse("1 2 3")


def test_bit():
    config = {"verify": "exception"}
    field = tree.Field(None, name="c", datatype="bit", config=config)
    c = converters.get_converter(field, config=config)
    with pytest.raises(exceptions.E04):
        c.parse("T")


def test_bit_mask():
    config = {"verify": "exception"}
    with pytest.warns(exceptions.W39) as w:
        field = tree.Field(None, name="c", datatype="bit", config=config)
        c = converters.get_converter(field, config=config)
        c.output(True, True)
    assert len(w) == 1


def test_boolean():
    config = {"verify": "exception"}
    field = tree.Field(None, name="c", datatype="boolean", config=config)
    c = converters.get_converter(field, config=config)
    with pytest.raises(exceptions.E05):
        c.parse("YES")


def test_boolean_array():
    config = {"verify": "exception"}
    field = tree.Field(None, name="c", datatype="boolean", arraysize="*", config=config)
    c = converters.get_converter(field, config=config)
    r, mask = c.parse("TRUE FALSE T F 0 1")
    assert_array_equal(r, [True, False, True, False, False, True])


def test_invalid_type():
    config = {"verify": "exception"}
    with pytest.raises(exceptions.E06):
        field = tree.Field(None, name="c", datatype="foobar", config=config)
        converters.get_converter(field, config=config)


def test_precision():
    config = {"verify": "exception"}

    field = tree.Field(None, name="c", datatype="float", precision="E4", config=config)
    c = converters.get_converter(field, config=config)
    assert c.output(266.248, False) == "266.2"

    field = tree.Field(None, name="c", datatype="float", precision="F4", config=config)
    c = converters.get_converter(field, config=config)
    assert c.output(266.248, False) == "266.2480"


def test_integer_overflow():
    config = {"verify": "exception"}

    field = tree.Field(None, name="c", datatype="int", config=config)
    c = converters.get_converter(field, config=config)
    with pytest.raises(exceptions.W51):
        c.parse("-2208988800", config=config)


@pytest.mark.parametrize("value", [np.iinfo(np.int32).min, np.iinfo(np.int32).max])
def test_int_parse_range_limits(value):
    """
    Test that the int converter's parse, given the smallest or the largest
    32-bit int as a string, returns that value unmasked.
    """
    field = tree.Field(None, name="c", datatype="int")
    c = converters.get_converter(field)
    assert c.parse(str(value)) == (value, False)


def test_int_parse_null_value():
    """
    Test that the int converter's parse, given "-1" on a field whose null is
    -1, returns -1 masked.
    """
    field = tree.Field(None, name="c", datatype="int")
    field.values.null = "-1"
    c = converters.get_converter(field)
    assert c.parse("-1") == (-1, True)


def test_int_parse_empty():
    """
    Test that the int converter's parse for VOTable 1.3 or later, given an
    empty string, returns 0 masked.
    """
    config = {"version_1_3_or_later": True}
    field = tree.Field(None, name="c", datatype="int", config=config)
    c = converters.get_converter(field, config=config)
    assert c.parse("", config=config) == (0, True)


def test_float_default_precision():
    config = {"verify": "exception"}

    field = tree.Field(None, name="c", datatype="float", arraysize="4", config=config)
    c = converters.get_converter(field, config=config)
    assert (
        c.output([1, 2, 3, 8.9990234375], [False, False, False, False])
        == "1 2 3 8.9990234375"
    )


def test_vararray():
    votable = tree.VOTableFile()
    resource = tree.Resource()
    votable.resources.append(resource)
    table = tree.TableElement(votable)
    resource.tables.append(table)

    tabarr = []
    heads = ["headA", "headB", "headC"]
    types = ["char", "double", "int"]

    vals = [["A", 1.0, 2], ["B", 2.0, 3], ["C", 3.0, 4]]
    for i in range(len(heads)):
        tabarr.append(
            tree.Field(votable, name=heads[i], datatype=types[i], arraysize="*")
        )

    table.fields.extend(tabarr)
    table.create_arrays(len(vals))
    for i in range(len(vals)):
        values = tuple(vals[i])
        table.array[i] = values
    buff = io.BytesIO()
    votable.to_xml(buff)


def _parse_one_cell(field, cell):
    """
    Parse a VOTable with the FIELD element *field* and one TABLEDATA row
    holding *cell*.
    """
    xml = f"""<VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">
<RESOURCE><TABLE>{field}
<DATA><TABLEDATA><TR><TD>{cell}</TD></TR></TABLEDATA></DATA>
</TABLE></RESOURCE></VOTABLE>"""
    return parse(io.BytesIO(xml.encode()))


def _write_and_read_cell(votable, tabledata_format):
    """
    Write *votable* in *tabledata_format*, read it back, and return the cell
    in column c of the first row.
    """
    buffer = io.BytesIO()
    votable.to_xml(buffer, tabledata_format=tabledata_format)
    buffer.seek(0)
    return parse_single_table(buffer).array["c"][0]


@pytest.mark.parametrize("tabledata_format", ["tabledata", "binary", "binary2"])
def test_vararray_masked_element(tabledata_format):
    """
    Writing a double arraysize="*" cell with its middle element masked, then
    reading it back, gives the same values with only that element masked.
    """
    votable = _parse_one_cell(
        '<FIELD name="c" datatype="double" arraysize="*"/>', "1.5 2.5 3.5"
    )
    votable.get_first_table().array["c"][0][1] = np.ma.masked

    cell = _write_and_read_cell(votable, tabledata_format)

    assert cell.tolist() == [1.5, None, 3.5]


@pytest.mark.parametrize("tabledata_format", ["tabledata", "binary", "binary2"])
def test_array_vararray_masked_element(tabledata_format):
    """
    Writing a double arraysize="2x*" cell with one element masked, then
    reading it back, gives the same values with only that element masked.
    """
    votable = _parse_one_cell(
        '<FIELD name="c" datatype="double" arraysize="2x*"/>', "1.5 2.5 3.5 4.5"
    )
    votable.get_first_table().array["c"][0][0, 1] = np.ma.masked

    cell = _write_and_read_cell(votable, tabledata_format)

    assert cell.tolist() == [[1.5, None], [3.5, 4.5]]


@pytest.mark.parametrize("tabledata_format", ["tabledata", "binary", "binary2"])
def test_complex_vararray_masked_element(tabledata_format):
    """
    Writing a doubleComplex arraysize="*" cell with its middle element masked,
    then reading it back, gives the same values with only that element masked.
    """
    votable = _parse_one_cell(
        '<FIELD name="c" datatype="doubleComplex" arraysize="*"/>', "1 2 3 4 5 6"
    )
    votable.get_first_table().array["c"][0][1] = np.ma.masked

    cell = _write_and_read_cell(votable, tabledata_format)

    assert cell.tolist() == [1 + 2j, None, 5 + 6j]


@pytest.mark.parametrize("tabledata_format", ["tabledata", "binary", "binary2"])
def test_complex_array_masked_element(tabledata_format):
    """
    Writing a doubleComplex arraysize="3" cell with its middle element masked,
    then reading it back, gives the same values with only that element masked.
    """
    votable = _parse_one_cell(
        '<FIELD name="c" datatype="doubleComplex" arraysize="3"/>', "1 2 3 4 5 6"
    )
    votable.get_first_table().array["c"][0][1] = np.ma.masked

    cell = _write_and_read_cell(votable, tabledata_format)

    assert cell.tolist() == [1 + 2j, None, 5 + 6j]


def test_vararray_masked_element_written_as_null():
    """
    to_xml() in TABLEDATA of an int arraysize="*" cell with its middle element
    masked writes the null value of the FIELD for that element.
    """
    votable = _parse_one_cell(
        '<FIELD name="c" datatype="int" arraysize="*"><VALUES null="-1"/></FIELD>',
        "1 2 3",
    )
    votable.get_first_table().array["c"][0][1] = np.ma.masked
    buffer = io.BytesIO()

    votable.to_xml(buffer, tabledata_format="tabledata")

    assert b"<TD>1 -1 3</TD>" in buffer.getvalue()


def test_vararray_masked_int_element_without_null_warns():
    """
    to_xml() in TABLEDATA of an int arraysize="*" cell with no null value and
    its middle element masked writes NaN for that element and warns W31.
    """
    votable = _parse_one_cell('<FIELD name="c" datatype="int" arraysize="*"/>', "1 2 3")
    votable.get_first_table().array["c"][0][1] = np.ma.masked
    buffer = io.BytesIO()

    with pytest.warns(exceptions.W31):
        votable.to_xml(buffer, tabledata_format="tabledata")

    assert b"<TD>1 NaN 3</TD>" in buffer.getvalue()


def test_vararray_masked_bit_element_warns():
    """
    to_xml() in TABLEDATA of a bit arraysize="*" cell with its middle element
    masked writes the value of that element and warns W39.
    """
    votable = _parse_one_cell('<FIELD name="c" datatype="bit" arraysize="*"/>', "0 1 0")
    votable.get_first_table().array["c"][0][1] = np.ma.masked
    buffer = io.BytesIO()

    with pytest.warns(exceptions.W39):
        votable.to_xml(buffer, tabledata_format="tabledata")

    assert b"<TD>0 1 0</TD>" in buffer.getvalue()


def test_gemini_v1_2():
    """
    see Pull Request 4782 or Issue 4781 for details.
    """
    table = parse_single_table(get_pkg_data_filename("data/gemini.xml"))
    assert table is not None

    tt = table.to_table()
    assert (
        tt["access_url"][0]
        == "http://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/data/pub/GEMINI/"
        "S20120515S0064?runid=bx9b1o8cvk1qesrt"
    )


def test_overflow_binary_converter():
    """Regression for #20302: overflow for binary conversion
    We test that we can parse a binary votable that contains all numeric types with
    extreme values.
    """
    content = b"""<?xml version="1.0" encoding="utf-8"?>
    <VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.3" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xsi:schemaLocation="http://www.ivoa.net/xml/VOTable/v1.3 http://www.ivoa.net/xml/VOTable/VOTable-1.4.xsd">
    <RESOURCE type="results">
    <TABLE nrows="3">
    <FIELD ID="bit_column" datatype="bit" name="bit_column"/>
    <FIELD ID="unsignedByte_column" datatype="unsignedByte" name="unsignedByte_column"/>
    <FIELD ID="short_column" datatype="short" name="short_column">
        <VALUES null="-32768"/>
    </FIELD>
    <FIELD ID="int_column" datatype="int" name="int_column">
        <VALUES null="-2147483648"/>
    </FIELD>
    <FIELD ID="long_column" datatype="long" name="long_column">
        <VALUES null="-9223372036854775808"/>
    </FIELD>
    <FIELD ID="float_column" datatype="float" name="float_column">
        <VALUES null="-3.4028235e+38"/>
    </FIELD>
    <FIELD ID="double_column" datatype="double" name="double_column">
        <VALUES null="-1.7976931348623157e+308"/>
    </FIELD>
    <DATA>
        <BINARY>
        <STREAM encoding="base64">
    AACAAIAAAACAAAAAAAAAAP9/////7////////wj/f/9/////f/////////9/f///f+////////8IgAPoAAAAKgAAAAJUC+QAQEj1w0AFvwqLFFdp     </STREAM>
        </BINARY>
    </DATA>
    </TABLE>
    </RESOURCE>
    </VOTABLE>"""
    table = parse_single_table(io.BytesIO(content))
    assert list(table.to_table()["bit_column"]) == [False, True, True]
