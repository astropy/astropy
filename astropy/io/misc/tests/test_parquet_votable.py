import copy

import numpy as np
import pytest

import astropy.units as u
from astropy.io.misc.parquet import (
    read_parquet_votable,
    write_parquet_votable,
)
from astropy.table import Table
from astropy.utils.data import get_pkg_data_filename
from astropy.utils.exceptions import AstropyUserWarning
from astropy.utils.misc import _NOT_OVERWRITING_MSG_MATCH

# Skip all tests in this file if we cannot import pyarrow
pa = pytest.importorskip("pyarrow")
pq = pytest.importorskip("pyarrow.parquet")


number_of_objects = 10
ids = [f"COSMOS_{ii}" for ii in range(number_of_objects)]
redshift = np.random.uniform(low=0, high=3, size=number_of_objects)
mass = np.random.uniform(low=1e8, high=1e10, size=number_of_objects)
sfr = np.random.uniform(low=1, high=100, size=number_of_objects)

input_table = Table(
    [ids, redshift, mass, sfr],
    names=["id", "z", "mass", "sfr"],
)

column_metadata = {
    "id": {
        "unit": "",
        "ucd": "meta.id",
        "utype": "none",
        "description": "The ID of the galaxy.",
    },
    "z": {
        "unit": "",
        "ucd": "src.redshift",
        "utype": "none",
        "description": "The redshift of the galaxy.",
    },
    "mass": {
        "unit": "solMass",
        "ucd": "phys.mass",
        "utype": "none",
        "description": "The stellar mass of the galaxy.",
    },
    "sfr": {
        "unit": "solMass / yr",
        "ucd": "phys.SFR",
        "utype": "none",
        "description": "The star formation rate of the galaxy.",
    },
}


def test_parquet_votable(tmp_path):
    """Test writing and reading a votable into a parquet file"""
    filename = tmp_path / "test_votable.parq"

    write_parquet_votable(input_table, filename, metadata=column_metadata)

    loaded_table = read_parquet_votable(filename)

    # Compare data content, but not metadata (input had none)
    assert np.all(input_table == loaded_table)


@pytest.mark.parametrize("overwrite_metadata", [True, False])
def test_parquet_votable_input_column_unit(overwrite_metadata, tmp_path):
    """Test round trip of a table that has column units"""
    filename = tmp_path / "test_votable.parq"

    modified_input = copy.deepcopy(input_table)
    modified_input["mass"].unit = u.kg

    write_parquet_votable(
        modified_input,
        filename,
        metadata=column_metadata,
        overwrite_metadata=overwrite_metadata,
    )

    loaded_table = read_parquet_votable(filename)

    # Compare data content
    assert np.all(modified_input == loaded_table)

    assert (
        modified_input["mass"].unit == loaded_table["mass"].unit
    ) is not overwrite_metadata
    assert loaded_table["sfr"].unit == u.solMass / u.yr


@pytest.mark.xfail(reason="TODO fix: existing column metadata is ignored")
def test_parquet_votable_input_column_metadata(tmp_path):
    """Test preservation of column metadata"""
    filename = tmp_path / "test_votable.parq"

    modified_input = copy.deepcopy(input_table)
    modified_input["mass"].meta["foo"] = "bar"
    write_parquet_votable(modified_input, filename, metadata=column_metadata)

    loaded_table = read_parquet_votable(filename)

    assert "foo" in loaded_table["mass"].meta
    assert loaded_table["mass"].meta["foo"] == "bar"


@pytest.mark.xfail(reason="TODO fix: existing metadata is ignored")
def test_parquet_votable_input_metadata(tmp_path):
    """Test preservation of table metadata"""
    filename = tmp_path / "test_votable.parq"

    modified_input = copy.deepcopy(input_table)
    modified_input.meta["table_foo"] = "table_bar"
    write_parquet_votable(modified_input, filename, metadata=column_metadata)

    loaded_table = read_parquet_votable(filename)

    assert "table_foo" in loaded_table.meta
    assert loaded_table.meta["table_foo"] == "table_bar"


def test_compare_parquet_votable(tmp_path):
    """'parquet.votable' preserves column units and metadata unlike 'parquet'"""

    filename = tmp_path / "test_votable.parq"
    write_parquet_votable(input_table, filename, metadata=column_metadata)

    with pytest.warns(AstropyUserWarning, match="No table::len"):
        parquet_table = Table.read(filename, format="parquet")

    # VOParquet read derives string lengths from the embedded VOTable XML,
    # so no table::len warning should be emitted.
    parquet_votable = Table.read(filename, format="parquet.votable")

    assert len(parquet_table["sfr"].meta) == 0
    assert parquet_table["sfr"].unit is None

    assert parquet_votable["sfr"].meta["ucd"] == "phys.SFR"
    assert parquet_votable["sfr"].unit == u.solMass / u.yr


def test_write_from_votable_existing_metadata(tmp_path):
    """Read a votable into a Table and write it out as 'parquet.votable' preserving metadata"""
    output_filename = tmp_path / "test_votable.parq"
    input_data = get_pkg_data_filename("data/gaia_source_dr3_select_1_result.vot")

    input_t = Table.read(input_data)

    with pytest.raises(NotImplementedError):
        # Write out the VOTable into a parquet, preserving the metadata
        # without providing an extra dictionary
        input_t.write(output_filename, format="parquet.votable")

        loaded_table = Table.read(output_filename, format="parquet.votable")

        assert np.all(input_t == loaded_table)
        for attr in ["meta", "unit", "dtype", "description"]:
            assert getattr(input_t["ra"], attr) == getattr(loaded_table["ra"], attr)


# Not sure this use case should be supported at all
@pytest.mark.xfail(reason="TODO fix: metadata could be overwritten")
def test_write_from_votable_overriding_metadata(tmp_path):
    """Read a votable into a Table and write it out as 'parquet.votable' preserving metadata"""
    output_filename = tmp_path / "test_votable.parq"
    input_data = get_pkg_data_filename("data/gaia_source_dr3_select_1_result.vot")

    input_t = Table.read(input_data)

    new_metadata = {
        "SOURCE_ID": {
            "description": "Updated description",
        },
    }
    # Write out the VOTable into a parquet, preserving the metadata
    # without providing an extra dictionary
    input_t.write(
        output_filename,
        format="parquet.votable",
        metadata=new_metadata,
        overwrite_metadata=True,
    )

    loaded_table = Table.read(output_filename, format="parquet.votable")

    assert loaded_table["SOURCE_ID"].description == "Updated description"


def test_read_write_existing(tmp_path):
    """Test writing an existing file without overwriting."""
    filename = tmp_path / "test_votable.parquet"
    with open(filename, "w"):
        # create empty file
        pass

    with pytest.raises(OSError, match=_NOT_OVERWRITING_MSG_MATCH):
        write_parquet_votable(input_table, filename, metadata=column_metadata)


def _write_voparquet(path, data, votable_xml):
    """Write a minimal VOParquet file using pyarrow directly.

    This bypasses astropy's writer to simulate a TAP service producing
    a VOParquet file without the table::len metadata.
    """
    pa_table = pa.table(data)
    metadata = {
        b"IVOA.VOTable-Parquet.version": b"1.0",
        b"IVOA.VOTable-Parquet.content": votable_xml.encode(),
    }
    pq.write_table(pa_table.replace_schema_metadata(metadata), path)


def test_read_parquet_votable_no_warning(tmp_path):
    """Reading a VOParquet file must not emit table::len warnings."""
    filename = tmp_path / "test.parq"
    write_parquet_votable(input_table, filename, metadata=column_metadata)

    loaded_table = Table.read(filename, format="parquet.votable")

    assert np.all(input_table == loaded_table)


def test_read_parquet_votable_string_dtype_from_arraysize(tmp_path):
    """String column dtype must use arraysize from the VOTable XML, not scanned data."""
    votable_xml = (
        "<?xml version='1.0' encoding='utf-8'?>"
        '<VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">'
        '<RESOURCE type="results"><TABLE>'
        '<FIELD name="band" ID="band" datatype="char" arraysize="20"/>'
        "</TABLE></RESOURCE></VOTABLE>"
    )
    filename = tmp_path / "test.parq"
    _write_voparquet(
        filename, {"band": pa.array(["r", "g", "i"], type=pa.string())}, votable_xml
    )

    loaded = Table.read(filename, format="parquet.votable")

    assert loaded["band"].dtype == np.dtype("U20")


def test_read_parquet_votable_variable_arraysize(tmp_path):
    """Variable-length string columns (arraysize='*') use object dtype without warning."""
    votable_xml = (
        "<?xml version='1.0' encoding='utf-8'?>"
        '<VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">'
        '<RESOURCE type="results"><TABLE>'
        '<FIELD name="label" ID="label" datatype="char" arraysize="*"/>'
        "</TABLE></RESOURCE></VOTABLE>"
    )
    filename = tmp_path / "test.parq"
    _write_voparquet(
        filename,
        {"label": pa.array(["short", "a longer label"], type=pa.string())},
        votable_xml,
    )

    loaded = Table.read(filename, format="parquet.votable")

    assert loaded["label"].dtype == np.dtype("object")
    assert list(loaded["label"]) == ["short", "a longer label"]


def test_read_parquet_votable_scalar_char(tmp_path):
    """Scalar char columns (no arraysize) get width 1 per VOTable spec."""
    votable_xml = (
        "<?xml version='1.0' encoding='utf-8'?>"
        '<VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">'
        '<RESOURCE type="results"><TABLE>'
        '<FIELD name="flag" ID="flag" datatype="char"/>'
        "</TABLE></RESOURCE></VOTABLE>"
    )
    filename = tmp_path / "test.parq"
    _write_voparquet(
        filename, {"flag": pa.array(["a", "b", "c"], type=pa.string())}, votable_xml
    )

    loaded = Table.read(filename, format="parquet.votable")

    assert loaded["flag"].dtype == np.dtype("U1")


def test_read_table_parquet_string_still_warns(tmp_path):
    """Plain parquet files without table::len metadata still warn."""
    filename = tmp_path / "test.parq"
    # Write with pyarrow directly, as astropy's own writer adds table::len
    pq.write_table(
        pa.table({"col": pa.array(["foo", "bar"], type=pa.string())}), filename
    )

    with pytest.warns(AstropyUserWarning, match="No table::len"):
        Table.read(filename, format="parquet")


def test_read_parquet_votable_nulls(tmp_path):
    """Parquet nulls are masked, and integer columns stay integers."""
    votable_xml = (
        "<?xml version='1.0' encoding='utf-8'?>"
        '<VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">'
        '<RESOURCE type="results"><TABLE>'
        '<FIELD name="x" ID="x" datatype="double"/>'
        '<FIELD name="n" ID="n" datatype="int"/>'
        "</TABLE></RESOURCE></VOTABLE>"
    )
    filename = tmp_path / "test.parq"
    _write_voparquet(
        filename,
        {"x": pa.array([1.0, None]), "n": pa.array([1, None], type=pa.int32())},
        votable_xml,
    )

    loaded = Table.read(filename, format="parquet.votable")

    assert loaded["n"].dtype == np.int32
    assert loaded["x"].mask.tolist() == [False, True]
    assert loaded["n"].mask.tolist() == [False, True]


def test_write_parquet_votable_dataless_table(tmp_path):
    """The VOTable in the file metadata has no DATA, and nulls are written."""
    from astropy.io.votable import parse_voparquet
    from astropy.table import MaskedColumn

    table = Table({"n": MaskedColumn([1, 2], mask=[False, True]), "s": ["a", "b"]})
    filename = tmp_path / "test.parq"
    write_parquet_votable(
        table, filename, metadata={"n": {"unit": "m"}, "s": {"unit": None}}
    )

    content = pq.ParquetFile(filename).metadata.metadata[
        b"IVOA.VOTable-Parquet.content"
    ]
    assert b"<DATA" not in content
    assert b"PARQUET" not in content

    loaded = parse_voparquet(filename, verify="exception").get_first_table()
    assert loaded.array["n"].tolist() == [1, None]


def test_write_parquet_votable_unknown_metadata_key(tmp_path):
    with pytest.warns(AstropyUserWarning, match="'color' is not a valid VOT"):
        write_parquet_votable(
            input_table,
            tmp_path / "test.parq",
            metadata={name: {"color": "red"} for name in input_table.colnames},
        )


def test_parquet_votable_names_kept(tmp_path):
    """Column names that are not valid XML IDs come back unchanged."""
    from astropy.io.votable.exceptions import W03

    filename = tmp_path / "names.parq"
    with pytest.warns(W03):
        write_parquet_votable(
            Table({"my col": [1, 2]}), filename, metadata={"my col": {"unit": "m"}}
        )
    assert Table.read(filename, format="parquet.votable").colnames == ["my col"]


def test_read_parquet_votable_columns(tmp_path):
    """Arguments are passed on to parse_voparquet."""
    filename = tmp_path / "columns.parq"
    table = Table({"a": [1, 2], "b": [0.5, 1.5]})
    write_parquet_votable(
        table, filename, metadata={"a": {"unit": None}, "b": {"unit": "m"}}
    )

    loaded = Table.read(filename, format="parquet.votable", columns=["b"])
    assert loaded.colnames == ["b"]
    assert loaded["b"].unit == u.m
