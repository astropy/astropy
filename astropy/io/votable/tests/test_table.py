# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
Test the conversion to/from astropy.table.
"""

import io
import os
import pathlib
import struct
import warnings

import numpy as np
import pytest

from astropy import units as u
from astropy.io.votable import conf, from_table, is_votable, tree, validate
from astropy.io.votable.converters import (
    Char,
    UnicodeChar,
    get_converter,
    table_column_to_votable_datatype,
)
from astropy.io.votable.exceptions import (
    E01,
    E24,
    E25,
    W20,
    W39,
    W46,
    W47,
    W50,
    W55,
    W58,
    W59,
    W60,
    W61,
    W62,
    VOWarning,
)
from astropy.io.votable.table import parse, writeto
from astropy.io.votable.tree import Field, VOTableFile
from astropy.io.votable.xmlutil import check_token
from astropy.table import Column, MaskedColumn, Table, vstack
from astropy.table.table_helpers import simple_table
from astropy.utils.compat.optional_deps import HAS_PYARROW
from astropy.utils.data import (
    get_pkg_data_filename,
    get_pkg_data_fileobj,
    get_pkg_data_path,
)
from astropy.utils.misc import _NOT_OVERWRITING_MSG_MATCH


@pytest.fixture
def home_is_data(monkeypatch):
    """
    Pytest fixture to run a test case with tilde-prefixed paths.

    In the tilde-path case, environment variables are temporarily
    modified so that '~' resolves to the data directory.
    """
    path = get_pkg_data_path("data")
    # For Unix
    monkeypatch.setenv("HOME", path)
    # For Windows
    monkeypatch.setenv("USERPROFILE", path)


@pytest.fixture
def home_is_tmpdir(monkeypatch, tmp_path):
    """
    Pytest fixture to run a test case with tilde-prefixed paths.

    In the tilde-path case, environment variables are temporarily
    modified so that '~' resolves to the temp directory.
    """
    # For Unix
    monkeypatch.setenv("HOME", str(tmp_path))
    # For Windows
    monkeypatch.setenv("USERPROFILE", str(tmp_path))


def test_table(tmp_path):
    # Read the VOTABLE
    with np.errstate(over="ignore"):
        # https://github.com/astropy/astropy/issues/13341
        votable = parse(get_pkg_data_filename("data/regression.xml"))
    table = votable.get_first_table()
    astropy_table = table.to_table()

    for name in table.array.dtype.names:
        assert np.all(astropy_table.mask[name] == table.array.mask[name])

    votable2 = tree.VOTableFile.from_table(astropy_table)
    t = votable2.get_first_table()

    field_types = [
        ("string_test", {"datatype": "char", "arraysize": "*"}),
        ("string_test_2", {"datatype": "char", "arraysize": "10"}),
        ("unicode_test", {"datatype": "unicodeChar", "arraysize": "*"}),
        ("fixed_unicode_test", {"datatype": "unicodeChar", "arraysize": "10"}),
        ("string_array_test", {"datatype": "char", "arraysize": "4*"}),
        ("unsignedByte", {"datatype": "unsignedByte"}),
        ("short", {"datatype": "short"}),
        ("int", {"datatype": "int"}),
        ("intNoNull", {"datatype": "int"}),
        ("long", {"datatype": "long"}),
        ("double", {"datatype": "double"}),
        ("float", {"datatype": "float"}),
        ("array", {"datatype": "long", "arraysize": "2*"}),
        ("bit", {"datatype": "bit"}),
        ("bitarray", {"datatype": "bit", "arraysize": "3x2"}),
        ("bitvararray", {"datatype": "bit", "arraysize": "*"}),
        ("bitvararray2", {"datatype": "bit", "arraysize": "3x2*"}),
        ("floatComplex", {"datatype": "floatComplex"}),
        ("doubleComplex", {"datatype": "doubleComplex"}),
        ("doubleComplexArray", {"datatype": "doubleComplex", "arraysize": "*"}),
        ("doubleComplexArrayFixed", {"datatype": "doubleComplex", "arraysize": "2"}),
        ("boolean", {"datatype": "bit"}),
        ("booleanArray", {"datatype": "bit", "arraysize": "4"}),
        ("nulls", {"datatype": "int"}),
        ("nulls_array", {"datatype": "int", "arraysize": "2x2"}),
        ("precision1", {"datatype": "double"}),
        ("precision2", {"datatype": "double"}),
        ("doublearray", {"datatype": "double", "arraysize": "*"}),
        ("bitarray2", {"datatype": "bit", "arraysize": "16"}),
    ]

    for field, (name, d) in zip(t.fields, field_types):
        assert field.ID == name
        assert field.datatype == d["datatype"], (
            f"{name} expected {d['datatype']} but get {field.datatype}"
        )
        if "arraysize" in d:
            assert field.arraysize == d["arraysize"]

    # W39: Bit values can not be masked
    with pytest.warns(W39):
        writeto(votable2, str(tmp_path / "through_table.xml"))


def test_read_from_tilde_path(home_is_data):
    # Just test that these run without error for tilde-paths
    path = os.path.join("~", "regression.xml")
    with np.errstate(over="ignore"):
        # https://github.com/astropy/astropy/issues/13341
        votable = parse(path)
        Table.read(path, format="votable", table_id="main_table")


def test_read_through_table_interface(tmp_path):
    with np.errstate(over="ignore"):
        # https://github.com/astropy/astropy/issues/13341
        with get_pkg_data_fileobj("data/regression.xml", encoding="binary") as fd:
            t = Table.read(fd, format="votable", table_id="main_table")

    assert len(t) == 5

    # Issue 8354
    assert t["float"].format is None

    fn = tmp_path / "table_interface.xml"

    # W39: Bit values can not be masked
    with pytest.warns(W39):
        t.write(fn, table_id="FOO", format="votable")

    with open(fn, "rb") as fd:
        t2 = Table.read(fd, format="votable", table_id="FOO")

    assert len(t2) == 5


def test_read_through_table_interface2():
    with np.errstate(over="ignore"):
        # https://github.com/astropy/astropy/issues/13341
        with get_pkg_data_fileobj("data/regression.xml", encoding="binary") as fd:
            t = Table.read(fd, format="votable", table_id="last_table")

    assert len(t) == 0


def test_pass_kwargs_through_table_interface():
    # Table.read() should pass on keyword arguments meant for parse()
    filename = get_pkg_data_filename("data/nonstandard_units.xml")
    t = Table.read(filename, format="votable", unit_format="generic")
    assert t["Flux1"].unit == u.Unit("erg / (Angstrom cm2 s)")


def test_names_over_ids():
    with get_pkg_data_fileobj("data/names.xml", encoding="binary") as fd:
        votable = parse(fd)

    table = votable.get_first_table().to_table(use_names_over_ids=True)

    assert table.colnames == [
        "Name",
        "GLON",
        "GLAT",
        "RAdeg",
        "DEdeg",
        "Jmag",
        "Hmag",
        "Kmag",
        "G3.6mag",
        "G4.5mag",
        "G5.8mag",
        "G8.0mag",
        "4.5mag",
        "8.0mag",
        "Emag",
        "24mag",
        "f_Name",
    ]


def test_explicit_ids():
    with get_pkg_data_fileobj("data/names.xml", encoding="binary") as fd:
        votable = parse(fd)

    table = votable.get_first_table().to_table(use_names_over_ids=False)

    assert table.colnames == [
        "col1",
        "col2",
        "col3",
        "col4",
        "col5",
        "col6",
        "col7",
        "col8",
        "col9",
        "col10",
        "col11",
        "col12",
        "col13",
        "col14",
        "col15",
        "col16",
        "col17",
    ]


def test_table_read_with_unnamed_tables():
    """
    Issue #927.
    """
    with get_pkg_data_fileobj("data/names.xml", encoding="binary") as fd:
        t = Table.read(fd, format="votable")

    assert len(t) == 1


def test_votable_path_object():
    """
    Testing when votable is passed as pathlib.Path object #4412.
    """
    fpath = pathlib.Path(get_pkg_data_filename("data/names.xml"))
    table = parse(fpath).get_first_table().to_table()

    assert len(table) == 1
    assert int(table[0][3]) == 266


def test_from_table_without_mask():
    t = Table()
    c = Column(data=[1, 2, 3], name="a")
    t.add_column(c)
    output = io.BytesIO()
    t.write(output, format="votable")


def test_write_with_format():
    t = Table()
    c = Column(data=[1, 2, 3], name="a")
    t.add_column(c)

    output = io.BytesIO()
    t.write(output, format="votable", tabledata_format="binary")
    obuff = output.getvalue()
    assert b'VOTABLE version="1.4"' in obuff
    assert b"BINARY" in obuff
    assert b"TABLEDATA" not in obuff

    output = io.BytesIO()
    t.write(output, format="votable", tabledata_format="binary2")
    obuff = output.getvalue()
    assert b'VOTABLE version="1.4"' in obuff
    assert b"BINARY2" in obuff
    assert b"TABLEDATA" not in obuff


@pytest.mark.parametrize("name", ["a\tb", "a\nb", "a\rb", " ab", "ab ", "a  b"])
def test_invalid_token_name_warns(name):
    votable = from_table(Table({"target": ["x"]}))
    with pytest.warns(W58, match=".* may not round trip"):
        assert not check_token(name, "name")
    with pytest.warns(W58, match=".* may not round trip"):
        votable.get_first_table().fields[0].name = name


@pytest.mark.skipif(not HAS_PYARROW, reason="requires pyarrow")
@pytest.mark.parametrize("overwrite", [True, False])
def test_read_write_votable_parquet(tmp_path, overwrite):
    """
    Test to write and read VOTable with Parquet serialization
    """

    # Create some fake data
    number_of_objects = 10
    ids = [f"COSMOS_{ii:03g}" for ii in range(number_of_objects)]
    redshift = np.random.uniform(low=0, high=3, size=number_of_objects)
    mass = np.random.uniform(low=1e8, high=1e10, size=number_of_objects)
    sfr = np.random.uniform(low=1, high=100, size=number_of_objects)
    astropytab = Table([ids, redshift, mass, sfr], names=["id", "z", "mass", "sfr"])

    # Create Column metadata
    column_metadata = {
        "id": {"unit": "", "ucd": "meta.id", "utype": "none"},
        "z": {"unit": "", "ucd": "src.redshift", "utype": "none"},
        "mass": {"unit": "solMass", "ucd": "phys.mass", "utype": "none"},
        "sfr": {"unit": "solMass / yr", "ucd": "phys.SFR", "utype": "none"},
    }

    # Write VOTable with Parquet serialization
    filename = tmp_path / "test_votable_parquet.vot"
    astropytab.write(
        filename,
        column_metadata=column_metadata,
        overwrite=overwrite,
        format="votable.parquet",
    )

    # Check both files are written out
    assert set(os.listdir(tmp_path)) == {
        "test_votable_parquet.vot",
        "test_votable_parquet.vot.parquet",
    }

    # Open created VOTable with Parquet serialization
    with warnings.catch_warnings():
        warnings.simplefilter("always", ResourceWarning)
        votable = parse(filename)

    # Get table out
    votable_table = votable.resources[0].tables[0].array

    # compare tables
    assert (astropytab == votable_table).all()

    # Compare metadata
    # Note: VOTable parses empty units ("") as "---". This is
    # taken into account below by .replace("---","").
    saved_bool = []
    for kk, key in enumerate(column_metadata.keys()):
        for tag in column_metadata[key].keys():
            saved_bool.append(
                column_metadata[key][tag]
                == str(
                    eval(f"votable.resources[0].tables[0].fields[{kk}].{tag}")
                ).replace("---", "")
            )
    assert np.asarray(saved_bool).all()


@pytest.mark.skipif(not HAS_PYARROW, reason="requires pyarrow")
@pytest.mark.parametrize("format", [None, "votable.parquet"])
def test_stored_parquet_votable(format):
    # Ensures that parquet is found as relative to the votable and not the test file
    with warnings.catch_warnings():
        warnings.simplefilter("always", ResourceWarning)
        if format is None:
            stored_votable = Table.read(
                get_pkg_data_filename("data/parquet_binary.xml")
            )
        else:
            stored_votable = Table.read(
                get_pkg_data_filename("data/parquet_binary.xml"), format=format
            )

    assert len(stored_votable) == 10
    assert stored_votable.colnames == ["id", "z", "mass", "sfr"]
    assert stored_votable["sfr"].unit == u.solMass / u.year


def test_write_jybeam_unit(tmp_path, recwarn):
    t = Table(
        {
            "flux": [5 * (u.Jy / u.beam)],
            "foo": [0 * u.Unit("Crab", format="ogip")],
            "bar": [1 * u.def_unit("my_unit")],
        }
    )

    # Crab raises warning outside of VO standards, purely from units.
    assert len(recwarn) == 1
    assert issubclass(recwarn[0].category, u.UnitsWarning)
    assert "Crab" in str(recwarn[0].message)

    filename = tmp_path / "test.xml"
    t.write(filename, format="votable", overwrite=True)

    # Have to use recwarn instead of pytest.warns() because the second run in
    # the double run job does not see these warnings; perhaps something to do
    # with io.votable warning handling. The first run should produce 2 warnings.
    n_warns = len(recwarn)
    assert n_warns in (1, 3)
    if n_warns == 3:
        assert issubclass(recwarn[1].category, W50)
        assert "Crab" in str(recwarn[1].message)
        assert issubclass(recwarn[2].category, W50)
        assert "my_unit" in str(recwarn[2].message)

    t_rt = Table.read(filename, format="votable")

    # No new warnings are emitted on roundtrip read.
    assert len(recwarn) == n_warns
    assert t_rt["flux"].unit == t["flux"].unit

    # These are not VOUnit so while string would match, not same unit instance.
    assert t_rt["foo"].unit.to_string() == t["foo"].unit.to_string()
    assert t_rt["bar"].unit.to_string() == t["bar"].unit.to_string()


def test_write_overwrite(tmp_path):
    t = simple_table(3, 3)
    filename = tmp_path / "overwrite_test.vot"
    t.write(filename, format="votable")
    with pytest.raises(OSError, match=_NOT_OVERWRITING_MSG_MATCH):
        t.write(filename, format="votable")
    t.write(filename, format="votable", overwrite=True)


def test_write_tilde_path(home_is_tmpdir):
    fname = os.path.join("~", "output")

    t = Table()
    t["a"] = [1, 2, 3]
    t.write(fname, format="votable", tabledata_format="binary")

    # Ensure the tilde-prefixed path wasn't treated literally
    assert not os.path.exists(fname)

    with open(os.path.expanduser(fname)) as f:
        obuff = f.read()
    assert 'VOTABLE version="1.4"' in obuff
    assert "BINARY" in obuff
    assert "TABLEDATA" not in obuff


@pytest.mark.parametrize("path_format", ["plain", "tilde"])
def test_writeto(path_format, tmp_path, home_is_tmpdir):
    if path_format == "plain":
        # pathlib.Path objects are not accepted by votable.writeto, so convert
        # to a string
        fname = str(tmp_path / "writeto_test.vot")
    else:
        fname = os.path.join("~", "writeto_test.vot")

    t = Table()
    t["a"] = [1, 2, 3]
    vt = from_table(t)
    writeto(vt, fname)

    if path_format == "tilde":
        # Ensure the tilde-prefixed path wasn't treated literally
        assert not os.path.exists(fname)

    with open(os.path.expanduser(fname)) as f:
        obuff = f.read()
    assert 'VOTABLE version="1.4"' in obuff
    assert "BINARY" not in obuff
    assert "TABLEDATA" in obuff


def test_empty_table():
    votable = parse(get_pkg_data_filename("data/empty_table.xml"))
    table = votable.get_first_table()
    table.to_table()


def test_no_field_not_empty_table():
    votable = parse(get_pkg_data_filename("data/no_field_not_empty_table.xml"))
    table = votable.get_first_table()
    assert len(table.fields) == 0
    assert len(table.infos) == 1


def test_no_field_not_empty_table_exception():
    with pytest.raises(E25):
        parse(
            get_pkg_data_filename("data/no_field_not_empty_table.xml"),
            verify="exception",
        )


def test_binary2_masked_strings():
    """
    Issue #8995.
    """
    # Read a VOTable which sets the null mask bit for each empty string value.
    votable = parse(get_pkg_data_filename("data/binary2_masked_strings.xml"))
    table = votable.get_first_table()
    astropy_table = table.to_table()

    # Ensure string columns have no masked values and can be written out
    assert not np.any(table.array.mask["epoch_photometry_url"])
    output = io.BytesIO()
    astropy_table.write(output, format="votable")


def test_validate_output_invalid():
    """
    Issue #12603. Test that we get the correct output from votable.validate with an invalid
    votable.
    """
    # A votable with errors
    invalid_votable_filepath = get_pkg_data_filename("data/regression.xml")

    # When output is None, check that validate returns validation output as a string
    validate_out = validate(invalid_votable_filepath, output=None)
    assert isinstance(validate_out, str)
    # Check for known error string
    assert "E02: Incorrect number of elements in array." in validate_out

    # When output is not set, check that validate returns a bool
    validate_out = validate(invalid_votable_filepath)
    assert isinstance(validate_out, bool)
    # Check that validation output is correct (votable is not valid)
    assert validate_out is False


def test_validate_output_valid():
    """
    Issue #12603. Test that we get the correct output from votable.validate with a valid
    votable.
    """
    # A valid votable. (Example from the votable standard:
    # https://www.ivoa.net/documents/VOTable/20191021/REC-VOTable-1.4-20191021.html )
    valid_votable_filepath = get_pkg_data_filename("data/valid_votable.xml")

    # When output is None, check that validate returns validation output as a string
    validate_out = validate(valid_votable_filepath, output=None)
    assert isinstance(validate_out, str)
    # Check for known good output string
    assert "astropy.io.votable found no violations" in validate_out

    # When output is not set, check that validate returns a bool
    validate_out = validate(valid_votable_filepath)
    assert isinstance(validate_out, bool)
    # Check that validation output is correct (votable is valid)
    assert validate_out is True


def test_binary2_single_bounded_char_array():
    """
    Test that variable length char arrays with a max length
    (arraysize="128*") are read correctly in BINARY2 format.
    """
    votable = parse(get_pkg_data_filename("data/binary2_variable_length_char.xml"))
    table = votable.get_first_table()
    astropy_table = table.to_table()

    assert len(astropy_table) == 1
    assert (
        astropy_table[0]["access_format"]
        == "application/x-votable+xml;content=datalink"
    )

    output = io.BytesIO()
    astropy_table.write(output, format="votable", tabledata_format="binary2")
    output.seek(0)

    votable2 = parse(output)
    table2 = votable2.get_first_table()
    astropy_table2 = table2.to_table()

    assert len(astropy_table2) == 1
    assert (
        astropy_table2[0]["access_format"]
        == "application/x-votable+xml;content=datalink"
    )


def test_binary2_bounded_variable_length_char():
    """
    Test that max length variable length char arrays (arraysize="128*")
    are correctly serialized and deserialized correctly
    """
    votable = tree.VOTableFile()
    resource = tree.Resource()
    votable.resources.append(resource)
    table = tree.TableElement(votable)
    resource.tables.append(table)

    table.fields.append(
        tree.Field(
            votable,
            name="bounded_char",
            datatype="char",
            arraysize="128*",
            ID="bounded_char",
        )
    )

    table.create_arrays(2)
    table.array[0]["bounded_char"] = "Short string"
    table.array[1]["bounded_char"] = "Longer string that still fits the 128 characters"

    for format_name in ["tabledata", "binary", "binary2"]:
        bio = io.BytesIO()

        if format_name == "binary2":
            votable.version = "1.3"
            table._config = table._config or {}
            table._config["version_1_3_or_later"] = True

        table.format = format_name
        votable.to_xml(bio)
        bio.seek(0)

        votable2 = parse(bio)
        table2 = votable2.get_first_table()

        assert table2.fields[0].arraysize == "128*", (
            f"Failed to preserve arraysize with format {format_name}"
        )
        assert table2.array[0]["bounded_char"] == "Short string", (
            f"Data mismatch with format {format_name}"
        )
        assert (
            table2.array[1]["bounded_char"]
            == "Longer string that still fits the 128 characters"
        ), f"Data mismatch with format {format_name}"


def test_binary2_bounded_variable_length_char_edge_cases():
    """
    Test edge cases for bounded variable-length char arrays in BINARY2 format
    """
    votable = tree.VOTableFile()
    resource = tree.Resource()
    votable.resources.append(resource)
    table = tree.TableElement(votable)
    resource.tables.append(table)

    table._config = table._config or {}

    table.fields.append(
        tree.Field(
            votable,
            name="bounded_char",
            datatype="char",
            arraysize="10*",
            ID="bounded_char",
        )
    )

    table.create_arrays(3)
    table.array[0]["bounded_char"] = ""
    table.array[1]["bounded_char"] = "1234567890"
    table.array[2]["bounded_char"] = "12345"

    bio = io.BytesIO()

    votable.version = "1.3"
    table._config["version_1_3_or_later"] = True
    table.format = "binary2"

    votable.to_xml(bio)
    bio.seek(0)

    votable2 = parse(bio)
    table2 = votable2.get_first_table()

    assert table2.fields[0].arraysize == "10*", "Failed to preserve arraysize"
    assert table2.array[0]["bounded_char"] == "", "Empty string not preserved"
    assert table2.array[1]["bounded_char"] == "1234567890", (
        "Maximum length string not preserved"
    )
    assert table2.array[2]["bounded_char"] == "12345", (
        "Partial length string not preserved"
    )


def test_binary2_char_fields_vizier_data():
    """
    Test parsing a VOTable from a Vizier query which includes bounded
    variable-length char arrays (e.g., arraysize="7*").

    Related astropy issue:
    https://github.com/astropy/astropy/issues/8737
    """
    sample_file = get_pkg_data_filename("data/vizier_b2_votable.xml")

    votable = parse(sample_file)
    table = votable.get_first_table()

    assert table.fields[7].ID == "CS"
    assert table.fields[7].arraysize == "7*"
    assert table.fields[8].ID == "Morph"
    assert table.fields[8].arraysize == "7*"

    assert table.array[0]["CS"] == ""

    bio = io.BytesIO()
    table.format = "binary2"
    votable.version = "1.3"
    table._config["version_1_3_or_later"] = True
    votable.to_xml(bio)
    bio.seek(0)

    votable2 = parse(bio)
    table2 = votable2.get_first_table()

    assert table2.fields[7].arraysize == "7*"
    assert table2.fields[8].arraysize == "7*"

    assert table2.array[0]["CS"] == ""
    assert table2.array[4]["CS"] == ""


def test_char_bounds_validation():
    """
    Test that char converter correctly validates the bounds.
    """
    votable = tree.VOTableFile()
    field = tree.Field(
        votable, name="bounded_char", datatype="char", arraysize="2*", ID="bounded_char"
    )

    converter = get_converter(field)

    long_string = "abcdefgh"
    with pytest.warns(W46) as record:
        value, mask = converter.parse(long_string, {}, None)

    assert any("char" in str(w.message) and "2" in str(w.message) for w in record)

    if hasattr(converter, "_binoutput_var"):
        with pytest.warns(W46) as record:
            result = converter._binoutput_var(long_string, False)

        assert any("char" in str(w.message) and "2" in str(w.message) for w in record)


def test_binary2_bounded_char_warnings():
    """
    Test that appropriate warnings are issued when strings exceed
    the maximum length in bounded variable-length char arrays.
    """
    votable = tree.VOTableFile()
    resource = tree.Resource()
    votable.resources.append(resource)
    table = tree.TableElement(votable)
    resource.tables.append(table)

    table.fields.append(
        tree.Field(
            votable,
            name="bounded_char",
            datatype="char",
            arraysize="5*",
            ID="bounded_char",
        )
    )

    table.create_arrays(1)
    table.array[0]["bounded_char"] = "abcdefghijklmnopqrstu"

    bio = io.BytesIO()
    votable.version = "1.3"
    table._config = table._config or {}
    table._config["version_1_3_or_later"] = True
    table.format = "binary2"
    votable.to_xml(bio)
    bio.seek(0)

    votable2 = parse(bio)
    with pytest.warns(W46) as record:
        field = votable2.get_first_table().fields[0]
        value, mask = field.converter.parse("Too long value", {}, None)

    assert any("arraysize" in str(w.message) or "5" in str(w.message) for w in record)


def test_binary2_bounded_unichar_valid():
    """
    Test that variable length unicodeChars with a maximum length are correctly
    serialized and deserialized in BINARY2 format.
    """
    votable = tree.VOTableFile()
    resource = tree.Resource()
    votable.resources.append(resource)
    table = tree.TableElement(votable)
    resource.tables.append(table)

    table.fields.append(
        tree.Field(
            votable,
            name="bounded_unichar",
            datatype="unicodeChar",
            arraysize="10*",
            ID="bounded_unichar",
        )
    )

    table.create_arrays(3)
    table.array[0]["bounded_unichar"] = ""
    table.array[1]["bounded_unichar"] = "áéíóú"
    table.array[2]["bounded_unichar"] = "áéíóúÁÉÍÓ"

    for format_name in ["tabledata", "binary", "binary2"]:
        bio = io.BytesIO()

        if format_name == "binary2":
            votable.version = "1.3"
            table._config = table._config or {}
            table._config["version_1_3_or_later"] = True

        table.format = format_name
        votable.to_xml(bio)
        bio.seek(0)

        votable2 = parse(bio)
        table2 = votable2.get_first_table()

        assert table2.fields[0].arraysize == "10*", (
            f"Arraysize not preserved in {format_name} format"
        )

        assert table2.array[0]["bounded_unichar"] == "", (
            f"Empty string not preserved in {format_name} format"
        )
        assert table2.array[1]["bounded_unichar"] == "áéíóú", (
            f"Unicode string not preserved in {format_name} format"
        )
        assert table2.array[2]["bounded_unichar"] == "áéíóúÁÉÍÓ", (
            f"Full-length string not preserved in {format_name} format"
        )


def test_unichar_bounds_validation():
    """
    Test that unicodeChar converter correctly validates bounds and issues warnings.
    """
    votable = tree.VOTableFile()
    field = tree.Field(
        votable,
        name="bounded_unichar",
        datatype="unicodeChar",
        arraysize="5*",
        ID="bounded_unichar",
    )

    converter = get_converter(field)

    long_string = "áéíóúÁÉÍÓÚabcdefgh"
    with pytest.warns(W46) as record:
        value, mask = converter.parse(long_string, {}, None)

    assert any(
        "unicodeChar" in str(w.message) and "5" in str(w.message) for w in record
    )

    if hasattr(converter, "_binoutput_var"):
        with pytest.warns(W46) as record:
            result = converter._binoutput_var(long_string, False)

        assert any(
            "unicodeChar" in str(w.message) and "5" in str(w.message) for w in record
        )


def test_char_invalid_arraysize_raises_e01():
    """
    Test that an invalid arraysize for a char field raises E01.
    """

    class DummyField:
        name = "dummy"
        ID = "dummy_id"
        arraysize = "invalid*"

    field = DummyField()
    config = {}

    with pytest.raises(E01) as excinfo:
        Char(field, config)

    err_msg = str(excinfo.value)
    assert "invalid" in err_msg
    assert "char" in err_msg
    assert "dummy_id" in err_msg


def test_unicodechar_invalid_arraysize_raises_e01():
    """
    Test that an invalid arraysize for a unicodechar field raises E01.
    """

    class DummyField:
        name = "dummy"
        ID = "dummy_id"
        arraysize = "invalid*"

    field = DummyField()
    config = {}

    with pytest.raises(E01) as excinfo:
        UnicodeChar(field, config)

    err_msg = str(excinfo.value)
    assert "invalid" in err_msg
    assert "unicode" in err_msg
    assert "dummy_id" in err_msg


def test_char_exceeding_arraysize():
    """
    Test that appropriate warnings are issued when strings exceed
    the maximum length.
    """
    votable = VOTableFile()

    field = Field(
        votable, name="field_name", datatype="char", arraysize="5", ID="field_id"
    )
    converter = Char(field)
    test_value = "Value that is too long for the field"

    with pytest.warns(W46) as record:
        result, mask = converter.parse(test_value)

    assert any("char" in str(w.message) and "5" in str(w.message) for w in record)

    def mock_read(size):
        if size == 4:
            return struct.pack(">I", 10)
        else:
            return b"0123456789"

    with pytest.warns(W46) as record:
        result, mask = converter._binparse_var(mock_read)

    assert any("char" in str(w.message) and "5" in str(w.message) for w in record)
    assert result == "0123456789"
    assert mask is False


def test_unicodechar_binparse_var_exceeds_arraysize():
    """
    Test that a warning is issued when reading a unicodeChar array in
    binary2 serialization that exceeds the specified max length.
    """
    votable = tree.VOTableFile()
    field = tree.Field(
        votable,
        name="field_name",
        datatype="unicodeChar",
        arraysize="5*",
        ID="field_id",
    )

    converter = get_converter(field)

    def mock_read(size):
        if size == 4:
            return struct.pack(">I", 10)
        else:
            return "0123456789".encode("utf_16_be")

    with pytest.warns(W46) as record:
        result, mask = converter.binparse(mock_read)

    assert any(
        "unicodeChar" in str(w.message) and "5" in str(w.message) for w in record
    )

    assert result == "0123456789"
    assert mask is False


def test_char_utf8_truncation_fixed_length():
    votable = tree.VOTableFile()
    votable.version = "1.6"
    resource = tree.Resource()
    votable.resources.append(resource)
    table = tree.TableElement(votable)
    resource.tables.append(table)

    table.fields.append(
        tree.Field(
            votable,
            name="utf8_char",
            datatype="char",
            arraysize="10",
            ID="utf8_char",
        )
    )

    table.create_arrays(3)
    table.array[0]["utf8_char"] = "café"

    for format_name in ["binary", "binary2"]:
        bio = io.BytesIO()
        table.format = format_name
        votable.to_xml(bio)
        bio.seek(0)

        votable2 = parse(bio)
        table2 = votable2.get_first_table()

        assert table2.array[0]["utf8_char"] == "café"
        assert isinstance(table2.array[2]["utf8_char"], str)


def test_char_arraysize_semantics_version_difference():
    votable_pre = tree.VOTableFile()
    votable_pre.version = "1.4"
    resource_pre = tree.Resource()
    votable_pre.resources.append(resource_pre)
    table_pre = tree.TableElement(votable_pre)
    resource_pre.tables.append(table_pre)

    table_pre.fields.append(
        tree.Field(
            votable_pre,
            name="char_field",
            datatype="char",
            arraysize="5",
            ID="char_field",
        )
    )
    table_pre.create_arrays(1)
    table_pre.array[0]["char_field"] = "hello"

    bio_pre = io.BytesIO()
    table_pre.format = "binary"
    votable_pre.to_xml(bio_pre)
    pre_1_6_bytes = bio_pre.getvalue()

    votable_16 = tree.VOTableFile()
    votable_16.version = "1.6"
    resource_16 = tree.Resource()
    votable_16.resources.append(resource_16)
    table_16 = tree.TableElement(votable_16)
    resource_16.tables.append(table_16)

    table_16.fields.append(
        tree.Field(
            votable_16,
            name="char_field",
            datatype="char",
            arraysize="5",
            ID="char_field",
        )
    )
    table_16.create_arrays(1)
    table_16.array[0]["char_field"] = "café"

    bio_16 = io.BytesIO()
    table_16.format = "binary"
    votable_16.to_xml(bio_16)

    bio_pre.seek(0)
    votable_pre_parsed = parse(bio_pre)
    assert votable_pre_parsed.get_first_table().array[0]["char_field"] == "hello"

    bio_16.seek(0)
    votable_16_parsed = parse(bio_16)
    assert votable_16_parsed.get_first_table().array[0]["char_field"] == "café"


def test_char_utf8_tabledata_encoding():
    votable = tree.VOTableFile()
    votable.version = "1.6"

    resource = tree.Resource()
    votable.resources.append(resource)
    table = tree.TableElement(votable)
    resource.tables.append(table)

    table.fields.append(
        tree.Field(
            votable,
            name="utf8_field",
            datatype="char",
            arraysize="*",
            ID="utf8_field",
        )
    )

    table.create_arrays(2)
    table.array[0]["utf8_field"] = "test"
    table.array[1]["utf8_field"] = "café"

    bio = io.BytesIO()
    table.format = "tabledata"
    votable.to_xml(bio)
    bio.seek(0)

    votable2 = parse(bio)
    table2 = votable2.get_first_table()
    assert table2.array[0]["utf8_field"] == "test"
    assert table2.array[1]["utf8_field"] == "café"

    xml_content = bio.getvalue().decode("utf-8")
    assert "café" in xml_content


def test_char_utf8_numpy_dtype_round_trip():
    votable = tree.VOTableFile()
    votable.version = "1.6"

    resource = tree.Resource()
    votable.resources.append(resource)
    table = tree.TableElement(votable)
    resource.tables.append(table)

    table.fields.append(
        tree.Field(
            votable,
            name="utf8_chars",
            datatype="char",
            arraysize="20",
            ID="utf8_chars",
        )
    )

    table.create_arrays(1)
    table.array[0]["utf8_chars"] = "café"

    astropy_table = table.to_table()

    votable2 = tree.VOTableFile.from_table(astropy_table)
    table2 = votable2.get_first_table()

    assert table2.fields[0].datatype == "char"
    assert table2.array[0]["utf8_chars"] == "café"


def test_char_utf8_width_numpy_dtype():
    votable = tree.VOTableFile()
    votable.version = "1.6"

    resource = tree.Resource()
    votable.resources.append(resource)
    table = tree.TableElement(votable)
    resource.tables.append(table)

    table.fields.append(
        tree.Field(
            votable,
            name="utf8_chars",
            datatype="char",
            arraysize="20",
            width=5,
            ID="utf8_chars",
        )
    )

    table.create_arrays(2)
    table.array[0]["utf8_chars"] = "café"
    table.array[1]["utf8_chars"] = "hello"

    astropy_table = table.to_table()

    assert astropy_table["utf8_chars"].dtype == np.dtype("U5")
    assert astropy_table["utf8_chars"][0] == "café"
    assert astropy_table["utf8_chars"][1] == "hello"


def test_char_utf8_width_round_trip():
    bio = io.BytesIO()

    votable = tree.VOTableFile()
    votable.version = "1.6"

    resource = tree.Resource()
    votable.resources.append(resource)
    table = tree.TableElement(votable)
    resource.tables.append(table)

    table.fields.append(
        tree.Field(
            votable,
            name="name",
            datatype="char",
            arraysize="40",
            width=10,
            ID="name",
        )
    )

    table.create_arrays(2)
    table.array[0]["name"] = "café"
    table.array[1]["name"] = "ascii"

    votable.to_xml(bio)
    bio.seek(0)

    votable2 = parse(bio)
    table2 = votable2.get_first_table()

    assert table2.fields[0].datatype == "char"
    assert table2.fields[0].arraysize == "40"
    assert table2.fields[0].width == 10

    astropy_table = table2.to_table()
    assert astropy_table["name"].dtype == np.dtype("U10")
    assert astropy_table["name"][0] == "café"
    assert astropy_table["name"][1] == "ascii"


def test_char_utf8_width_binary():
    bio = io.BytesIO()

    votable = tree.VOTableFile()
    votable.version = "1.6"

    resource = tree.Resource()
    votable.resources.append(resource)
    table = tree.TableElement(votable)
    resource.tables.append(table)

    table.fields.append(
        tree.Field(
            votable,
            name="val",
            datatype="char",
            arraysize="20",
            width=5,
            ID="val",
        )
    )

    table.create_arrays(2)
    table.array[0]["val"] = "café"  # 5 UTF-8 bytes, 4 chars
    table.array[1]["val"] = "hi"

    votable.to_xml(bio, tabledata_format="binary")
    bio.seek(0)

    votable2 = parse(bio)
    table2 = votable2.get_first_table()
    astropy_table = table2.to_table()

    assert astropy_table["val"].dtype == np.dtype("U5")
    assert astropy_table["val"][0] == "café"
    assert astropy_table["val"][1] == "hi"


def test_char_invalid_utf8_handling():
    field = tree.Field(
        tree.VOTableFile(),
        name="char_field",
        datatype="char",
        arraysize="10",
        ID="test",
    )

    converter = Char(field, {"version_1_6_or_later": True})
    read = io.BytesIO(struct.pack(">I", 4) + b"ab\xff\xfe").read

    with pytest.warns(W60, match="not valid UTF-8"):
        result, mask = converter._binparse_var(read)
    assert result == "ab\ufffd\ufffd"
    assert mask is False


@pytest.mark.parametrize("fmt", ["binary", "binary2"])
@pytest.mark.parametrize("arraysize", ["8", "8*", "*"])
def test_char_utf8_in_pre_16_binary(fmt, arraysize):
    votable = tree.VOTableFile(version="1.5")
    resource = tree.Resource()
    votable.resources.append(resource)
    table = tree.TableElement(votable)
    resource.tables.append(table)
    table.fields.append(
        tree.Field(votable, name="s", datatype="char", arraysize=arraysize)
    )
    table.create_arrays(1)
    table.array[0]["s"] = "ΛCDM"

    bio = io.BytesIO()
    with pytest.warns(E24, match="non-ASCII"):
        votable.to_xml(bio, tabledata_format=fmt)
    bio.seek(0)
    with pytest.warns(W55, match="non-ASCII"):
        table2 = parse(bio, verify="warn").get_first_table()
    assert table2.array[0]["s"] == "ΛCDM"


@pytest.mark.parametrize(
    "data, size, expected",
    [
        (b"abc", 5, b"abc"),
        (b"abcdef", 3, b"abc"),
        ("aΛb".encode(), 2, b"a"),  # cut inside the 2-byte Λ
        ("aΛb".encode(), 3, "aΛ".encode()),
        ("a€".encode(), 3, b"a"),  # cut inside the 3-byte €
        ("😀".encode(), 3, b""),  # cut inside a 4-byte sequence
        (b"a\xffbc", 3, b"a\xffb"),  # invalid bytes are left alone
    ],
)
def test_truncate_utf8(data, size, expected):
    from astropy.io.votable.converters import _truncate_utf8

    assert _truncate_utf8(data, size) == expected


@pytest.mark.parametrize("fmt", ["tabledata", "binary", "binary2"])
def test_char_width_too_small_warns(fmt):
    votable = tree.VOTableFile(version="1.6")
    resource = tree.Resource()
    votable.resources.append(resource)
    table = tree.TableElement(votable)
    resource.tables.append(table)
    table.fields.append(tree.Field(votable, name="s", datatype="char", arraysize="8"))
    table.create_arrays(1)
    table.array[0]["s"] = "ABCDEFG"
    # A wrong width, as written by a buggy producer
    table.fields[0].width = 2

    bio = io.BytesIO()
    votable.to_xml(bio, tabledata_format=fmt)
    bio.seek(0)
    with pytest.warns(W61, match=r'width="2" but contains a longer value'):
        table2 = parse(bio, verify="warn").get_first_table()
    assert table2.array[0]["s"] == "AB"


@pytest.mark.parametrize(
    "arraysize, value, expected",
    [
        ("4", "ΛΛΛ", "ΛΛ"),  # 6 bytes into 4, without splitting a Λ
        (None, "Λ", ""),  # a scalar char holds one byte, so Λ cannot fit
    ],
)
def test_char_fixed_binary_truncation_warns(arraysize, value, expected):
    votable = tree.VOTableFile(version="1.6")
    resource = tree.Resource()
    votable.resources.append(resource)
    table = tree.TableElement(votable)
    resource.tables.append(table)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", W47)
        table.fields.append(
            tree.Field(votable, name="s", datatype="char", arraysize=arraysize)
        )
    table.create_arrays(1)
    table.array[0]["s"] = value

    bio = io.BytesIO()
    with pytest.warns(W46, match="too long"):
        votable.to_xml(bio, tabledata_format="binary")
    bio.seek(0)
    assert parse(bio).get_first_table().array[0]["s"] == expected


def _one_cell_votable(version, datatype, arraysize, value):
    votable = tree.VOTableFile(version=version)
    resource = tree.Resource()
    votable.resources.append(resource)
    table = tree.TableElement(votable)
    resource.tables.append(table)
    table.fields.append(
        tree.Field(votable, name="s", datatype=datatype, arraysize=arraysize)
    )
    table.create_arrays(1)
    table.array[0]["s"] = value
    return votable


@pytest.mark.parametrize(
    "arraysize, fmt",
    [
        ("4", "tabledata"),
        ("4*", "tabledata"),
        ("4*", "binary"),
        ("4*", "binary2"),
    ],
)
def test_char_too_long_is_truncated_with_warning(arraysize, fmt):
    # "ΛΛΛ" fits the U4 column (3 characters) but is 6 UTF-8 bytes.
    votable = _one_cell_votable("1.6", "char", arraysize, "ΛΛΛ")
    bio = io.BytesIO()
    with pytest.warns(W46, match="too long for specified length of 4"):
        votable.to_xml(bio, tabledata_format=fmt)
    bio.seek(0)
    assert parse(bio, verify="exception").get_first_table().array[0]["s"] == "ΛΛ"


def test_char_too_long_tabledata_pre_16():
    # Before 1.6 arraysize counts characters.
    field = tree.Field(None, name="s", datatype="char", arraysize="3", config={})
    converter = get_converter(field, config={})
    with pytest.warns(W46, match="too long"):
        assert converter.output("abcdef", False) == "abc"


@pytest.mark.parametrize("fmt", ["tabledata", "binary"])
@pytest.mark.parametrize("arraysize", ["3", "3*"])
def test_char_widened_column_not_truncated(arraysize, fmt):
    table = _one_cell_votable("1.4", "char", arraysize, "abc").get_first_table()
    table = table.to_table()

    bio = io.BytesIO()
    table.write(bio, format="votable", tabledata_format=fmt)
    bio.seek(0)
    assert parse(bio).get_first_table().fields[0].arraysize == arraysize

    widened = vstack([table, Table({"s": ["abcdefgh"]})])
    bio = io.BytesIO()
    widened.write(bio, format="votable", tabledata_format=fmt)
    bio.seek(0)
    result = parse(bio).get_first_table()
    assert result.fields[0].arraysize == arraysize.replace("3", "8")
    assert list(result.array["s"]) == ["abc", "abcdefgh"]


def test_char_unbounded_arraysize_kept_for_fixed_width_column():
    col = Column(
        np.array(["abc"], dtype="U5"),
        meta={"_votable_string_dtype": "char", "_votable_arraysize": "*"},
    )
    assert table_column_to_votable_datatype(col) == {
        "datatype": "char",
        "arraysize": "*",
    }


@pytest.mark.parametrize("fmt", ["tabledata", "binary"])
def test_write_warnings_not_hidden_by_verify_ignore(fmt):
    bio = io.BytesIO()
    _one_cell_votable("1.4", "char", "3", "abc").to_xml(bio)
    bio.seek(0)
    votable = parse(bio, verify="ignore")
    votable.get_first_table().array[0]["s"] = "zł"

    with pytest.warns(E24, match="non-ASCII"):
        votable.to_xml(io.BytesIO(), tabledata_format=fmt)


@pytest.mark.parametrize("fmt", ["tabledata", "binary", "binary2"])
@pytest.mark.parametrize("arraysize", ["3", "3*"])
def test_unicodechar_non_bmp(fmt, arraysize):
    # 3 UTF-16 code units
    votable = _one_cell_votable("1.5", "unicodeChar", arraysize, "a😀")
    bio = io.BytesIO()
    with pytest.warns(W62, match="outside the Basic Multilingual Plane"):
        votable.to_xml(bio, tabledata_format=fmt)
    bio.seek(0)
    assert parse(bio).get_first_table().array[0]["s"] == "a😀"

    # 4 UTF-16 code units
    votable = _one_cell_votable("1.5", "unicodeChar", arraysize, "ab😀")
    bio = io.BytesIO()
    with pytest.warns(W62), pytest.warns(W46, match="too long"):
        votable.to_xml(bio, tabledata_format=fmt)
    bio.seek(0)
    assert parse(bio).get_first_table().array[0]["s"] == "ab"


@pytest.mark.parametrize("fmt", ["tabledata", "binary", "binary2"])
def test_table_write_non_bmp_string_column(fmt):
    """
    Table.write() of the strings ["𝜆_obs", "flux"] writes a unicodeChar FIELD
    with arraysize="6", in UTF-16 code units, and warns W62; the strings read
    back unchanged.
    """
    table = Table({"s": ["𝜆_obs", "flux"]})
    bio = io.BytesIO()

    with pytest.warns(W62):
        table.write(bio, format="votable", tabledata_format=fmt)

    votable = parse(io.BytesIO(bio.getvalue()))
    assert votable.get_first_table().fields[0].arraysize == "6"
    assert votable.get_first_table().array["s"].tolist() == ["𝜆_obs", "flux"]


@pytest.mark.parametrize("dtype", ["<U5", ">U5"])
def test_unicodechar_arraysize_counts_utf16_units(dtype):
    """
    table_column_to_votable_datatype() of a column holding "𝜆_obs" gives
    arraysize="6", in UTF-16 code units, in either byte order.
    """
    column = Column(np.array(["𝜆_obs"], dtype=dtype))

    assert table_column_to_votable_datatype(column) == {
        "datatype": "unicodeChar",
        "arraysize": "6",
    }


def test_char_utf8_bounded_variable_length():
    votable = tree.VOTableFile()
    votable.version = "1.6"
    resource = tree.Resource()
    votable.resources.append(resource)
    table = tree.TableElement(votable)
    resource.tables.append(table)

    table.fields.append(
        tree.Field(
            votable,
            name="val",
            datatype="char",
            arraysize="20*",
            ID="val",
        )
    )

    table.create_arrays(3)
    table.array[0]["val"] = "café"
    table.array[1]["val"] = "hello"
    table.array[2]["val"] = ""

    for fmt in ["tabledata", "binary", "binary2"]:
        bio = io.BytesIO()
        table.format = fmt
        votable.to_xml(bio)
        bio.seek(0)

        votable2 = parse(bio)
        table2 = votable2.get_first_table()
        assert table2.array[0]["val"] == "café", f"fmt={fmt}"
        assert table2.array[1]["val"] == "hello", f"fmt={fmt}"
        assert table2.array[2]["val"] == "", f"fmt={fmt}"


def test_unicodechar_deprecation_warning_16():
    votable = tree.VOTableFile()
    votable.version = "1.6"
    with pytest.warns(W59, match="deprecated"):
        tree.Field(
            votable,
            name="uc",
            datatype="unicodeChar",
            arraysize="10",
            ID="uc",
        )


def test_unicodechar_deprecation_warning_once_per_field():
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        votable = _one_cell_votable("1.6", "unicodeChar", "10", "abc")
        for fmt in ["tabledata", "binary", "binary2"]:
            votable.to_xml(io.BytesIO(), tabledata_format=fmt)
    assert [w.category for w in caught] == [W59]


@pytest.mark.parametrize("fmt", ["tabledata", "binary", "binary2"])
def test_version_change_after_building_table(fmt):
    votable = _one_cell_votable("1.5", "char", "8", "ΛCDM")
    votable.version = "1.6"

    bio = io.BytesIO()
    with warnings.catch_warnings():
        warnings.simplefilter("error", E24)
        votable.to_xml(bio, tabledata_format=fmt)
    bio.seek(0)
    votable2 = parse(bio, verify="exception")
    assert votable2.version == "1.6"
    assert votable2.get_first_table().array[0]["s"] == "ΛCDM"


@pytest.mark.parametrize("fmt", ["tabledata", "binary", "binary2"])
def test_write_table_version(fmt):
    t = Table({"s": ["ΛCDM", "ab"]})

    bio = io.BytesIO()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        t.write(bio, format="votable", tabledata_format=fmt, version="1.5")
    bio.seek(0)
    votable = parse(bio, verify="exception")
    assert votable.version == "1.5"
    field = votable.get_first_table().fields[0]
    assert (field.datatype, field.arraysize, field.width) == ("unicodeChar", "4", None)
    assert list(votable.get_first_table().array["s"]) == ["ΛCDM", "ab"]

    assert from_table(t, version="1.6").version == "1.6"
    assert from_table(t).version == "1.4"


def test_versionless_file_read_as_pre_16():
    xml = """<?xml version="1.0" encoding="utf-8"?>
<VOTABLE xmlns="http://www.ivoa.net/xml/VOTable/v1.3">
 <RESOURCE><TABLE>
  <FIELD name="s" datatype="unicodeChar" arraysize="4"/>
  <DATA><TABLEDATA><TR><TD>ΛCDM</TD></TR></TABLEDATA></DATA>
 </TABLE></RESOURCE>
</VOTABLE>"""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        votable = parse(io.BytesIO(xml.encode()), verify="warn")
    assert [w.category for w in caught] == [W20]
    assert "Assuming 1.4" in str(caught[0].message)
    assert votable.version == "1.4"
    assert votable.get_first_table().array[0]["s"] == "ΛCDM"


@pytest.mark.parametrize("fmt", ["tabledata", "binary", "binary2"])
def test_str_columns_written_as_utf8_char_16(fmt):
    t = Table(
        {
            "ascii": ["abc", "de"],
            "utf8": ["ΛCDM", "x"],
            "latin": ["Piszkéstető", "x"],
            "obj": np.array(["ΛCDM", "longer value"], dtype=object),
        }
    )
    bio = io.BytesIO()
    with warnings.catch_warnings():
        warnings.simplefilter("error", W59)
        t.write(bio, format="votable", tabledata_format=fmt, version="1.6")

    bio.seek(0)
    votable = parse(bio)
    assert votable.version == "1.6"
    fields = {f.name: f for f in votable.get_first_table().fields}
    assert {f.datatype for f in fields.values()} == {"char"}
    assert (fields["ascii"].arraysize, fields["ascii"].width) == ("3", 3)
    # "ΛCDM" is 4 characters but 5 UTF-8 bytes.
    assert (fields["utf8"].arraysize, fields["utf8"].width) == ("5", 4)
    assert (fields["latin"].arraysize, fields["latin"].width) == ("13", 11)
    assert fields["obj"].arraysize == "*"

    t2 = votable.get_first_table().to_table()
    for name in t.colnames:
        assert list(t2[name]) == list(t[name])


def test_utf8_char_datatype_width():
    # Readers may assume ASCII when width equals arraysize
    col = Column(np.array(["Λ", "ab"], dtype="U10"))
    assert table_column_to_votable_datatype(col, version="1.6") == {
        "datatype": "char",
        "arraysize": "10",
        "width": None,
    }

    col = Column(["ΛCDM"], meta={"_votable_string_dtype": "char"})
    col.info.meta["_votable_arraysize"] = "4"
    assert table_column_to_votable_datatype(col, version="1.6")["arraysize"] == "5"

    col = Column(["ΛCDM"], meta={"_votable_string_dtype": "unicodeChar"})
    assert table_column_to_votable_datatype(col, version="1.6") == {
        "datatype": "char",
        "arraysize": "5",
        "width": 4,
    }

    # The unicodeChar bound counted characters
    col = Column(
        np.array(["ΛCDM", "ab"], dtype=object),
        meta={"_votable_string_dtype": "unicodeChar", "_votable_arraysize": "4*"},
    )
    assert table_column_to_votable_datatype(col, version="1.6") == {
        "datatype": "char",
        "arraysize": "5*",
    }


def test_utf8_char_datatype_empty_and_bounded():
    col = Column(np.array([], dtype="U3"))
    assert table_column_to_votable_datatype(col, version="1.6") == {
        "datatype": "char",
        "arraysize": "3",
        "width": 3,
    }

    col = Column(
        np.array(["ΛCDM"], dtype="U4"),
        meta={"_votable_string_dtype": "char", "_votable_arraysize": "4*"},
    )
    assert table_column_to_votable_datatype(col, version="1.6") == {
        "datatype": "char",
        "arraysize": "5*",
        "width": 4,
    }


def test_votable_metadata_not_in_table_meta():
    xml = """<?xml version="1.0" encoding="utf-8"?>
<VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">
 <RESOURCE><TABLE>
  <FIELD name="s" datatype="unicodeChar" arraysize="4"/>
  <DATA><TABLEDATA><TR><TD>ΛCDM</TD></TR></TABLEDATA></DATA>
 </TABLE></RESOURCE>
</VOTABLE>"""
    t = Table.read(io.BytesIO(xml.encode()), format="votable")
    assert not any(key.startswith("_votable") for key in t.meta)

    bio = io.BytesIO()
    with warnings.catch_warnings():
        warnings.simplefilter("error", W59)
        t.write(bio, format="votable", version="1.6")
    field = parse(io.BytesIO(bio.getvalue())).get_first_table().fields[0]
    assert (field.datatype, field.arraysize, field.width) == ("char", "5", 4)


def test_char_dtype_16():
    xml = """<?xml version="1.0" encoding="utf-8"?>
<VOTABLE version="1.6" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">
 <RESOURCE><TABLE>
  <FIELD name="fixed" datatype="char" arraysize="5"/>
  <FIELD name="narrow" datatype="char" arraysize="5" width="4"/>
  <FIELD name="wide" datatype="char" arraysize="5" width="9"/>
  <FIELD name="bounded" datatype="char" arraysize="5*"/>
  <DATA><TABLEDATA>
   <TR><TD>ΛCDM</TD><TD>ΛCDM</TD><TD>ΛCDM</TD><TD>ΛCDM</TD></TR>
  </TABLEDATA></DATA>
 </TABLE></RESOURCE>
</VOTABLE>"""
    t = Table.read(io.BytesIO(xml.encode()), format="votable")
    assert t.dtype == np.dtype(
        [("fixed", "U5"), ("narrow", "U4"), ("wide", "U5"), ("bounded", "U5")]
    )
    assert all(t[name][0] == "ΛCDM" for name in t.colnames)

    # FITS only takes ASCII
    for name in t.colnames:
        t[name][0] = "LCDM"
    t.write(io.BytesIO(), format="fits")


@pytest.mark.parametrize("version", [None, "1.5"])
def test_str_columns_written_as_unicodechar_pre_16(version):
    col = Column(["ΛCDM"])
    assert table_column_to_votable_datatype(col, version=version) == {
        "datatype": "unicodeChar",
        "arraysize": "4",
    }


def test_validate_tilde_path(home_is_data):
    validate(os.path.join("~", "valid_votable.xml"))


def test_is_votable_tilde_path(home_is_data):
    assert is_votable(os.path.join("~", "valid_votable.xml"))


class TestVerifyOptions:
    # Start off by checking the default (ignore)

    def test_default(self):
        parse(get_pkg_data_filename("data/gemini.xml"))

    # Then try the various explicit options

    def test_verify_ignore(self):
        parse(get_pkg_data_filename("data/gemini.xml"), verify="ignore")

    def test_verify_warn(self):
        with pytest.warns(VOWarning) as w:
            parse(get_pkg_data_filename("data/gemini.xml"), verify="warn")
        assert len(w) == 24

    def test_verify_exception(self):
        with pytest.raises(VOWarning):
            parse(get_pkg_data_filename("data/gemini.xml"), verify="exception")

    # Make sure that the default behavior can be set via configuration items

    def test_conf_verify_ignore(self):
        with conf.set_temp("verify", "ignore"):
            parse(get_pkg_data_filename("data/gemini.xml"))

    def test_conf_verify_warn(self):
        with conf.set_temp("verify", "warn"):
            with pytest.warns(VOWarning) as w:
                parse(get_pkg_data_filename("data/gemini.xml"))
            assert len(w) == 24

    def test_conf_verify_exception(self):
        with conf.set_temp("verify", "exception"):
            with pytest.raises(VOWarning):
                parse(get_pkg_data_filename("data/gemini.xml"))


# Some characters that XML forbids anywhere in a document.
# See https://www.w3.org/TR/xml/#NT-Char
FORBIDDEN_XML_CHARS = ["\x00", "\x0c", "\x1b", "\ufffe"]


@pytest.mark.parametrize("char", FORBIDDEN_XML_CHARS)
@pytest.mark.parametrize("attribute", ["name", "unit", "ucd", "description"])
def test_write_refuses_forbidden_xml_chars_in_attribute(char, attribute):
    votable = from_table(Table({"target": ["NGC 1068"]}))
    field = votable.get_first_table().fields[0]
    with warnings.catch_warnings():
        # A non-parseable unit warns on its own.  Ignore it here.
        warnings.simplefilter("ignore", W50)
        setattr(field, attribute, f"NGC{char}1068")

    with pytest.raises(ValueError, match="XML does not permit this character"):
        votable.to_xml(io.BytesIO())


@pytest.mark.parametrize("char", FORBIDDEN_XML_CHARS)
def test_write_refuses_forbidden_xml_chars_in_cell(tmp_path, char):
    t = Table({"target": [f"NGC{char}1068"]})

    with pytest.raises(ValueError, match="XML does not permit this character"):
        t.write(tmp_path / "test.vot", format="votable")


def test_write_refuses_forbidden_xml_chars_in_bytes_cell(tmp_path):
    """
    Table.write() of a bytes column holding a form feed raises a ValueError.
    From https://github.com/astropy/astropy/issues/20457
    """
    t = Table({"target": [b"NGC\x0c1068"]})

    with pytest.raises(ValueError, match="XML does not permit this character"):
        t.write(tmp_path / "test.vot", format="votable")


@pytest.mark.parametrize("char", ["\t", " ", "\x7f", "\xa0", "\ufffd", "\U0001d706"])
def test_write_allows_permitted_chars(tmp_path, char):
    """
    Table.write() as VOTable 1.6 of a string holding a character XML permits
    reads back unchanged.

    U+007F is inside [#x20-#xD7FF] and is easy to reject by mistake.
    U+1D706 (mathematical italic small lambda) is outside the Basic
    Multilingual Plane, in [#x10000-#x10FFFF].
    """
    path = tmp_path / "test.vot"
    value = f"NGC{char}1068"
    Table({"target": [value]}).write(path, format="votable", version="1.6")

    assert Table.read(path, format="votable")["target"][0] == value


# A null is excluded.  from_table() gives this column a fixed arraysize, and
# the fixed-length binary reader stops at the first null byte, so the value
# comes back truncated.  A variable-length column keeps it.  Either way that
# is the converter's doing, not XML's.
@pytest.mark.parametrize("char", [c for c in FORBIDDEN_XML_CHARS if c != "\x00"])
@pytest.mark.parametrize("fmt", ["binary", "binary2"])
def test_write_allows_forbidden_xml_chars_in_binary(char, fmt):
    # BINARY writes the data base64 encoded inside a STREAM element, so a
    # character that cannot appear in XML text is still representable there.
    # Only the TABLEDATA path, which writes the values as text, has to
    # refuse it.
    value = f"NGC{char}1068"
    votable = from_table(Table({"target": [value]}))
    votable.get_first_table().format = fmt
    buf = io.BytesIO()
    votable.to_xml(buf)

    assert (
        parse(io.BytesIO(buf.getvalue())).get_first_table().array["target"][0] == value
    )


def test_forbidden_xml_char_error_matches_on_both_paths():
    # The C table writer and the Python fallback reach the error by different
    # routes, so keep them reporting it identically.
    table = Table({"foo": [1.0, 2.0, 3.0], "target": ["a", "b", "c\x0cd"]})

    with pytest.raises(ValueError, match=r"in row 2, col 'target'") as c_path:
        from_table(table).to_xml(io.BytesIO(), _debug_python_based_parser=False)

    with pytest.raises(ValueError, match=r"in row 2, col 'target'") as python_path:
        from_table(table).to_xml(io.BytesIO(), _debug_python_based_parser=True)

    assert str(c_path.value) == str(python_path.value)


def test_forbidden_xml_char_error_skips_masked_cells():
    """
    to_xml() of a table with a masked int cell ahead of a cell holding a form
    feed raises a ValueError naming the form feed's cell, without warning.
    The C writer skips the masked cell, so finding the bad cell must too.
    """
    table = Table(
        {"n": MaskedColumn([1, 2], mask=[True, False]), "target": ["a", "b\x0cc"]}
    )

    with pytest.raises(ValueError, match=r"in row 1, col 'target'"):
        from_table(table).to_xml(io.BytesIO(), _debug_python_based_parser=False)
