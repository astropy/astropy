# Licensed under a 3-clause BSD style license - see LICENSE.rst
import base64
import filecmp
import gzip
import io
import os
import shutil
import subprocess
import sys
from pathlib import Path
from textwrap import dedent

import numpy as np
import pytest

import astropy
from astropy.io import fits
from astropy.io.votable import tree
from astropy.io.votable.exceptions import (
    E17,
    E26,
    W07,
    W08,
    W15,
    W19,
    W21,
    W27,
    W37,
    W41,
    W47,
    W54,
    W57,
)
from astropy.io.votable.table import parse, parse_single_table
from astropy.io.votable.tree import MivotBlock, Resource, VOTableFile
from astropy.table import Table
from astropy.tests.helper import require_subprocess
from astropy.utils.data import get_pkg_data_filename


def test_check_astroyear_fail():
    config = {"verify": "exception"}
    field = tree.Field(None, name="astroyear", arraysize="1")
    with pytest.raises(W07):
        tree.check_astroyear("X2100", field, config)


def test_string_fail():
    config = {"verify": "exception"}
    with pytest.raises(W08):
        tree.check_string(42, "foo", config)


def test_make_Fields():
    votable = VOTableFile()
    # ...with one resource...
    resource = Resource()
    votable.resources.append(resource)

    # ... with one table
    table = tree.TableElement(votable)
    resource.tables.append(table)

    table.fields.extend(
        [tree.Field(votable, name="Test", datatype="float", unit="mag")]
    )


def test_unit_format():
    data = parse(get_pkg_data_filename("data/irsa-nph-error.xml"))
    assert data._config["version"] == "1.0"
    assert tree._get_default_unit_format(data._config) == "cds"
    data = parse(get_pkg_data_filename("data/names.xml"))
    assert data._config["version"] == "1.1"
    assert tree._get_default_unit_format(data._config) == "cds"
    data = parse(get_pkg_data_filename("data/gemini.xml"))
    assert data._config["version"] == "1.2"
    assert tree._get_default_unit_format(data._config) == "cds"
    data = parse(get_pkg_data_filename("data/binary2_masked_strings.xml"))
    assert data._config["version"] == "1.3"
    assert tree._get_default_unit_format(data._config) == "cds"
    data = parse(get_pkg_data_filename("data/timesys.xml"))
    assert data._config["version"] == "1.4"
    assert tree._get_default_unit_format(data._config) == "vounit"


def test_namespace_warning():
    """
    A version 1.4 VOTable must use the same namespace as 1.3.
    (see https://www.ivoa.net/documents/VOTable/20191021/REC-VOTable-1.4-20191021.html#ToC16).
    """
    bad_namespace = b"""<?xml version="1.0" encoding="utf-8"?>
        <VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.4"
                               xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">
          <RESOURCE/>
        </VOTABLE>
    """
    with pytest.warns(W41):
        parse(io.BytesIO(bad_namespace), verify="exception")

    good_namespace_14 = b"""<?xml version="1.0" encoding="utf-8"?>
        <VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"
                               xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">
          <RESOURCE/>
        </VOTABLE>
    """
    parse(io.BytesIO(good_namespace_14), verify="exception")

    good_namespace_13 = b"""<?xml version="1.0" encoding="utf-8"?>
        <VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"
                               xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">
          <RESOURCE/>
        </VOTABLE>
    """
    parse(io.BytesIO(good_namespace_13), verify="exception")


def test_votable_values_empty_min_max():
    """Regression test for https://github.com/astropy/astropy/issues/16825"""
    with_empty_minmax = b"""<VOTABLE xmlns="http://www.ivoa.net/xml/VOTable/v1.3" version="1.4">
        <RESOURCE type="results">
          <TABLE name="main">
            <PARAM name="break" datatype="int" value=""/>
          <FIELD ID="hd" datatype="int" name="hd" ucd="meta.id;meta.main">
            <DESCRIPTION>HD number for this object</DESCRIPTION>
            <VALUES null="-2147483648">
              <MIN value=""/>
              <MAX value=""/>
            </VALUES>
          </FIELD>
          <DATA>
            <BINARY>
              <STREAM encoding="base64">AAMNIg==</STREAM>
            </BINARY>
          </DATA>
        </TABLE>
      </RESOURCE>
    </VOTABLE>
    """
    parse(io.BytesIO(with_empty_minmax), verify="exception")


def _assert_minmax_match(val, expected_val):
    """val can be number or numpy array; expected_val can be number or list"""
    if isinstance(val, np.ndarray):
        assert np.allclose(val, np.array(expected_val))
    else:
        assert val == expected_val


@pytest.mark.parametrize(
    ("testvals"),
    [
        {
            "dt": "float",
            "min": "1.2",
            "max": "3.4",
            "expected_min": 1.2,
            "expected_max": 3.4,
        },
        {
            "dt": "float",
            "min": "1.2 3.4",
            "max": "3.4 5.6",
            "expected_min": [1.2, 3.4],
            "expected_max": [3.4, 5.6],
        },
        {
            "dt": "double",
            "min": "1.2",
            "max": "3.4",
            "expected_min": 1.2,
            "expected_max": 3.4,
        },
        {
            "dt": "double",
            "min": "1.2 3.4",
            "max": "3.4 5.6",
            "expected_min": [1.2, 3.4],
            "expected_max": [3.4, 5.6],
        },
        {
            "dt": "unsignedByte",
            "min": "1",
            "max": "3",
            "expected_min": 1,
            "expected_max": 3,
        },
        {
            "dt": "unsignedByte",
            "min": "1 3",
            "max": "3 5",
            "expected_min": [1, 3],
            "expected_max": [3, 5],
        },
        {"dt": "short", "min": "1", "max": "3", "expected_min": 1, "expected_max": 3},
        {
            "dt": "short",
            "min": "1 3",
            "max": "3 5",
            "expected_min": [1, 3],
            "expected_max": [3, 5],
        },
        {"dt": "int", "min": "1", "max": "3", "expected_min": 1, "expected_max": 3},
        {
            "dt": "int",
            "min": "1 3",
            "max": "3 5",
            "expected_min": [1, 3],
            "expected_max": [3, 5],
        },
        {"dt": "long", "min": "1", "max": "3", "expected_min": 1, "expected_max": 3},
        {
            "dt": "long",
            "min": "1 3",
            "max": "3 5",
            "expected_min": [1, 3],
            "expected_max": [3, 5],
        },
    ],
)
def test_min_max_with_arrays(testvals):
    """When a FIELD/PARAM is an array type, ensure we accept (without warnings/exceptions)
    MIN and MAX values both as scalars (preferred except for some xtypes) or arrays."""
    minmax_template = """<VOTABLE xmlns="http://www.ivoa.net/xml/VOTable/v1.3" version="1.5">
        <RESOURCE type="results">
            <TABLE ID="result" name="result">
                <{param_or_field} arraysize="2" datatype="{dt}" name="param_or_field" xtype="interval">
                    <VALUES><MIN value="{min}"/><MAX value="{max}"/></VALUES>
                </{param_or_field}>
            </TABLE>
        </RESOURCE>
    </VOTABLE>
    """

    for param_or_field in ["PARAM", "FIELD"]:
        testvals["param_or_field"] = param_or_field
        xml_string = minmax_template.format(**testvals)
        xml_bytes = xml_string.encode("utf-8")

        # Parse without exceptions.
        vot = parse(io.BytesIO(xml_bytes), verify="exception")

        # Assert that the scalar or array values were parsed and stored as expected.
        param_or_field = vot.get_field_by_id_or_name("param_or_field")
        _assert_minmax_match(param_or_field.values.min, testvals["expected_min"])
        _assert_minmax_match(param_or_field.values.max, testvals["expected_max"])


def test_version():
    """
    VOTableFile.__init__ allows versions of '1.1' through '1.6'.
    VOTableFile.__init__ does not allow version of '1.0' anymore and now raises a ValueError as it does to other versions not supported.
    """
    # Exercise the checks in __init__
    for version in ("1.1", "1.2", "1.3", "1.4", "1.5", "1.6"):
        VOTableFile(version=version)
    for version in ("0.9", "1.0", "1.7", "2.0"):
        with pytest.raises(
            ValueError,
            match=r"should be in \('1.1', '1.2', '1.3', '1.4', "
            r"'1.5', '1.6'\).",
        ):
            VOTableFile(version=version)

    # Exercise the checks in the setter
    vot = VOTableFile()
    for version in ("1.1", "1.2", "1.3", "1.4", "1.5", "1.6"):
        vot.version = version
    for version in ("1.0", "1.7", "2.0"):
        with pytest.raises(
            ValueError,
            match=r"version should be in \('1.1', '1.2', '1.3', '1.4', "
            r"'1.5', '1.6'\).",
        ):
            vot.version = version

    # Exercise the checks in the parser.
    begin = b'<?xml version="1.0" encoding="utf-8"?><VOTABLE version="'
    middle = b'" xmlns="http://www.ivoa.net/xml/VOTable/v'
    end = (
        b'" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance"><RESOURCE/></VOTABLE>'
    )

    # Valid versions
    for bversion in (b"1.1", b"1.2", b"1.3"):
        parse(
            io.BytesIO(begin + bversion + middle + bversion + end), verify="exception"
        )
    parse(io.BytesIO(begin + b"1.4" + middle + b"1.3" + end), verify="exception")
    parse(io.BytesIO(begin + b"1.5" + middle + b"1.3" + end), verify="exception")

    # Invalid versions
    for bversion in (b"1.0", b"2.0"):
        with pytest.warns(W21), pytest.warns(W41):
            parse(
                io.BytesIO(begin + bversion + middle + bversion + end),
                verify="exception",
            )


def votable_xml_string(version):
    votable_file = VOTableFile(version=version)
    votable_file.resources.append(Resource())

    xml_bytes = io.BytesIO()
    votable_file.to_xml(xml_bytes)
    xml_bytes.seek(0)
    bstring = xml_bytes.read()
    return bstring.decode("utf-8")


def test_votable_tag():
    xml = votable_xml_string("1.1")
    assert 'xmlns="http://www.ivoa.net/xml/VOTable/v1.1"' in xml
    assert 'xsi:noNamespaceSchemaLocation="http://www.ivoa.net/xml/VOTable/v1.1"' in xml

    xml = votable_xml_string("1.2")
    assert 'xmlns="http://www.ivoa.net/xml/VOTable/v1.2"' in xml
    assert 'xsi:noNamespaceSchemaLocation="http://www.ivoa.net/xml/VOTable/v1.2"' in xml

    xml = votable_xml_string("1.3")
    assert 'xmlns="http://www.ivoa.net/xml/VOTable/v1.3"' in xml
    assert 'xsi:schemaLocation="http://www.ivoa.net/xml/VOTable/v1.3 ' in xml
    assert 'http://www.ivoa.net/xml/VOTable/VOTable-1.3.xsd"' in xml

    xml = votable_xml_string("1.4")
    assert 'xmlns="http://www.ivoa.net/xml/VOTable/v1.3"' in xml
    assert 'xsi:schemaLocation="http://www.ivoa.net/xml/VOTable/v1.3 ' in xml
    assert 'http://www.ivoa.net/xml/VOTable/VOTable-1.4.xsd"' in xml

    xml = votable_xml_string("1.5")
    assert 'xmlns="http://www.ivoa.net/xml/VOTable/v1.3"' in xml
    assert 'xsi:schemaLocation="http://www.ivoa.net/xml/VOTable/v1.3 ' in xml
    assert 'http://www.ivoa.net/xml/VOTable/VOTable-1.5.xsd"' in xml


def _squash_xml(data):
    """
    Utility squashing XML fragment to easier their comparison
    This function is only used in the test module. It was more convenient for comparing the xml.
    """
    return data.replace(" ", "").replace("\n", "").replace('"', "").replace("'", "")


def test_mivot_constructor():
    """
    Construct a MIVOT block with wrong tag to test the expected exception
    """
    with pytest.raises(ValueError, match="not well-formed"):
        MivotBlock(
            """
            <VODML xmlns="http://www.ivoa.net/xml/mivot" >
               <REPORT status="OK">Unit test mivot block1</REPORT>
               <WRONG TAG>
               </GLOBALS>
            </VODML>
            """
        )


def test_mivot_readout():
    """
    Test the MIVOT block extraction from a file against a reference block stored in data
    """
    votable = parse(get_pkg_data_filename("data/mivot_annotated_table.xml"))

    ref_data = ""
    for resource in votable.resources:
        with open(
            get_pkg_data_filename("data/mivot_block_custom_datatype.xml")
        ) as reference:
            ref_data = reference.read()
            assert _squash_xml(ref_data) == _squash_xml(resource.mivot_block.content)
        assert len(resource.tables) == 1


def test_mivot_write():
    """
    Build a VOTable, put a MIVOT block in the first resource, checks it can be retrieved
    as well as the following table
    """

    mivot_block = MivotBlock(
        """
    <VODML xmlns="http://www.ivoa.net/xml/mivot" >
       <REPORT status="OK">
       Unit test mivot block1
       </REPORT>
       <GLOBALS>
       </GLOBALS>
    </VODML>
    """
    )
    vtf = VOTableFile()
    mivot_resource = Resource()
    mivot_resource.type = "meta"
    mivot_resource.mivot_block = mivot_block
    # pack the meta resource in a top level resource
    r1 = Resource()
    r1.type = "results"
    r1.resources.append(mivot_resource)
    vtf.resources.append(r1)
    # Push the VOTable in an IOSTream (emulates a disk saving)
    buff = io.BytesIO()
    vtf.to_xml(buff)

    # Read the IOStream (emulates a disk readout)
    buff.seek(0)
    vtf2 = parse(buff)
    assert len(vtf2.resources) == 1
    for resource in vtf2.resources:
        assert _squash_xml(mivot_block.content) == _squash_xml(
            resource.mivot_block.content
        )
        assert len(resource.tables) == 0


def test_mivot_write_after_table():
    """
    Build a VOTable, put a MIVOT block and a table in the first resource, checks it can be retrieved
    as well as the following table
    """

    mivot_block = MivotBlock(
        """
    <VODML xmlns="http://www.ivoa.net/xml/mivot" >
      <REPORT status="OK">Unit test mivot block1</REPORT>
      <GLOBALS>
      </GLOBALS>
    </VODML>
    """
    )
    vtf = VOTableFile()
    mivot_resource = Resource()
    mivot_resource.type = "meta"
    mivot_resource.mivot_block = mivot_block
    # pack the meta resource in a top level resource
    r1 = Resource()
    r1.type = "results"
    i1 = tree.Info(name="test_name", value="test_value")
    r1.infos.append(i1)
    r1.resources.append(mivot_resource)
    t1 = tree.TableElement(vtf)
    t1.name = "t1"
    r1.tables.append(t1)
    vtf.resources.append(r1)
    # Push the VOTable in an IOSTream (emulates a disk saving)
    buff = io.BytesIO()
    vtf.to_xml(buff)

    # Read the IOStream (emulates a disk readout)
    buff.seek(0)
    vtf2 = parse(buff)
    assert len(vtf2.resources) == 1
    for resource in vtf2.resources:
        assert _squash_xml(mivot_block.content) == _squash_xml(
            resource.mivot_block.content
        )
        assert len(resource.tables) == 1


def test_write_no_mivot():
    """
    Build a VOTable, put an empty MIVOT block in the first resource, checks it can be retrieved
    as well as the following table
    """

    vtf = VOTableFile()
    mivot_resource = Resource()
    mivot_resource.type = "meta"
    # pack the meta resource in a top level resource
    r1 = Resource()
    r1.type = "results"
    r1.resources.append(mivot_resource)
    t1 = tree.TableElement(vtf)
    t1.name = "t1"
    r1.tables.append(t1)
    vtf.resources.append(r1)
    # Push the VOTable in an IOSTream (emulates a disk saving)
    buff = io.BytesIO()
    vtf.to_xml(buff)

    # Read the IOStream (emulates a disk readout)
    buff.seek(0)
    vtf2 = parse(buff)
    assert len(vtf2.resources) == 1
    for resource in vtf2.resources:
        assert (
            _squash_xml(resource.mivot_block.content)
            == "<VODMLxmlns=http://www.ivoa.net/xml/mivot><REPORTstatus=KO>NoMivotblock</REPORT></VODML>"
        )
        assert len(resource.tables) == 1


def test_mivot_write_after_resource():
    """
    Build a VOTable, put a MIVOT block in the first resource after another meta resource,
    checks it can be retrieved as well as the following table
    """

    mivot_block = MivotBlock(
        """
    <VODML xmlns="http://www.ivoa.net/xml/mivot" >
      <REPORT status="OK">Unit test mivot block1</REPORT>
      <GLOBALS>
      </GLOBALS>
    </VODML>
    """
    )
    vtf = VOTableFile()
    mivot_resource = Resource()
    mivot_resource.type = "meta"
    mivot_resource.mivot_block = mivot_block
    # pack the meta resource in a top level resource
    r1 = Resource()
    r1.type = "results"
    i1 = tree.Info(name="test_name", value="test_value")
    r1.infos.append(i1)
    meta_resource = Resource()
    meta_resource.type = "meta"
    r1.resources.append(meta_resource)
    r1.resources.append(mivot_resource)
    t1 = tree.TableElement(vtf)
    t1.name = "t1"
    r1.tables.append(t1)
    vtf.resources.append(r1)
    # Push the VOTable in an IOSTream (emulates a disk saving)
    buff = io.BytesIO()
    vtf.to_xml(buff)

    # Read the IOStream (emulates a disk readout)
    buff.seek(0)
    vtf2 = parse(buff)
    assert len(vtf2.resources) == 1
    for resource in vtf2.resources:
        assert _squash_xml(mivot_block.content) == _squash_xml(
            resource.mivot_block.content
        )
        assert len(resource.tables) == 1


def test_mivot_forbidden_write():
    """
    Build a meta resource containing a MIVOT block,
    build the dummy MIVOT block first.
    """
    mivot_block = MivotBlock(
        """
    <VODML xmlns="http://www.ivoa.net/xml/mivot" >
       <REPORT status="KO">Unit test mivot block1</REPORT>
       <GLOBALS/>
    </VODML>
    """
    )
    # package the MIVOT block in the resource
    mivot_resource = Resource()
    mivot_resource.type = "results"

    with pytest.raises(E26):
        # A MIVOT block must be with "type=meta"
        mivot_resource.mivot_block = mivot_block


def test_mivot_order(tmp_path):
    """
    Build a VOTable with 2 resources containing MivotBlock, parse it, and write it in a file.
    Then compare it with another file to see if the order of the elements in a resource is respected,
    in particular the MivotBlock which should be before the tables.
    """

    mivot_block = MivotBlock(
        """
    <VODML xmlns="http://www.ivoa.net/xml/mivot" >
    </VODML>
    """
    )
    vtf = VOTableFile()

    mivot_resource = Resource()
    mivot_resource.type = "meta"
    mivot_resource.mivot_block = mivot_block

    mivot_resource2 = Resource()
    mivot_resource2.type = "meta"
    mivot_resource2.mivot_block = mivot_block

    # R1 : 2 mivot_block, 2 tables, 1 description, 1 info, 1 CooSys
    r1 = Resource()
    r1.type = "results"

    t1 = tree.TableElement(vtf)
    t1.name = "t1"
    t2 = tree.TableElement(vtf)
    t2.name = "t2"

    r1.tables.append(t1)
    r1.tables.append(t2)

    r1.resources.append(mivot_resource)
    r1.resources.append(mivot_resource2)

    cs = tree.CooSys(ID="_XYZ", system="ICRS")
    r1.coordinate_systems.append(cs)
    i1 = tree.Info(name="test_name", value="test_value")
    r1.infos.append(i1)

    vtf.resources.append(r1)

    # R2 : 1 resource "results", 1 mivot_block and 1 table
    r2 = Resource()
    r2.type = "results"

    r3 = Resource()
    r3.type = "results"

    t3 = tree.TableElement(vtf)
    t3.name = "t3"
    r2.tables.append(t3)
    r2.resources.append(mivot_resource)
    r2.resources.append(r3)

    vtf.resources.append(r2)

    # Push the VOTable in an IOSTream (emulates a disk saving)
    buff = io.BytesIO()
    vtf.to_xml(buff)

    # Read the IOStream (emulates a disk readout)
    buff.seek(0)
    vtf2 = parse(buff)

    vpath = get_pkg_data_filename("data/test.order.xml")
    vpath_out = str(tmp_path / "test.order.out.xml")
    vtf2.to_xml(vpath_out)

    # We want to remove the xml header from the VOTable
    with open(vpath_out) as file:
        lines = file.readlines()
    # The xml header is on 2 lines (line 2 and 3)
    del lines[1]
    del lines[1]

    with open(vpath_out, "w") as file:
        file.writelines(lines)

    assert filecmp.cmp(vpath, vpath_out)


def test_version_checks_from_api():
    """Test that a VOTable can be constructed from APIs without triggering
    version check failure.
    """
    votable = VOTableFile()  # v1.4 by default
    resource = Resource()
    votable.resources.append(resource)
    table0 = tree.TableElement(votable)  # Will now get the version check config.
    resource.tables.append(table0)
    # Not allowed in older VOTable formats.
    votable.set_all_tables_format("binary2")

    with pytest.raises(W37):
        votable.set_all_tables_format("unknown")

    votable = VOTableFile(version="1.1")
    resource = Resource()
    votable.resources.append(resource)
    table0 = tree.TableElement(votable)
    resource.tables.append(table0)
    with pytest.raises(W37):
        votable.set_all_tables_format("binary2")

    with pytest.raises(NotImplementedError):
        votable.set_all_tables_format("fits")

    # Check TimeSys can be created (requires version config check).
    # Force exception to make it easier to test.
    config = {"verify": "exception"}
    votable = VOTableFile(version="1.4", config=config)
    _ = tree.TimeSys("REF", timescale="UTC", config=votable.config)

    votable = VOTableFile(version="1.1", config=config)
    with pytest.raises(W54):
        tree.TimeSys("REF", timescale="UTC", config=votable.config)

    # CooSys was deprecated only in v1.2 and refposition only allowed in 1.5.
    votable = VOTableFile(version="1.2", config=config)
    with pytest.raises(W27):
        tree.CooSys("REF", system="ICRS", config=votable.config)

    votable = VOTableFile(version="1.4", config=config)
    with pytest.raises(W57):
        tree.CooSys(
            "REF", system="ICRS", refposition="Something", config=votable.config
        )

    votable = VOTableFile(version="1.5", config=config)
    _ = tree.CooSys(
        "REF", system="ICRS", refposition="Something", config=votable.config
    )

    # Param construction will warn less if v1.0 and no name.
    # Must use internal API to force 1.0 version.
    votable._version = "1.0"
    votable._config.update(votable._get_version_checks())
    with pytest.warns(W47):
        tree.Param(votable, ID="REF")

    votable.version = "1.3"
    with pytest.warns((W47, W15)):
        tree.Param(votable, ID="REF", datatype="int")


def test_votablefile_write(tmp_path):
    vot = VOTableFile()
    vot.params.append(tree.Param(vot, name="TestParam", value="42", datatype="int"))
    vot.infos.append(tree.Info(name="TestInfo", value="hello"))

    out = tmp_path / "out.xml"
    vot.write(str(out))

    roundtripped = parse(str(out))
    assert roundtripped.params[0].name == "TestParam"
    assert roundtripped.infos[0].name == "TestInfo"

    # format kwarg should be accepted and ignored for API compatibility
    vot.write(str(out), format="votable")


@require_subprocess
def test_write_tabledata_row_as_long_as_buffer():
    """
    Test that Table.write to TABLEDATA, for a table whose one row is 256 bytes
    of XML, exits cleanly in a Python process using the debug memory
    allocator.

    256 bytes is the size of the C writer's first row buffer. The debug
    allocator aborts the process if anything was written past the end of a
    buffer.
    """
    code = dedent(
        """
        import io
        import re
        import sys

        # The astropy under test, which need not come first on this process's
        # own sys.path.
        sys.path.insert(0, sys.argv[1])

        from astropy.table import Table

        buffer = io.BytesIO()
        Table({"a": ["x" * 219]}).write(
            buffer, format="votable", tabledata_format="tabledata"
        )
        (row,) = re.findall(rb" *<TR>.*</TR>\\n", buffer.getvalue(), flags=re.DOTALL)
        assert len(row) == 256, len(row)
        """
    )
    result = subprocess.run(
        [sys.executable, "-c", code, str(Path(astropy.__file__).parents[1])],
        env=os.environ | {"PYTHONMALLOC": "debug"},
        timeout=300,
        check=False,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize("tabledata_format", ["tabledata", "binary", "binary2"])
def test_read_table_longer_than_first_allocation(tabledata_format):
    """
    Test that parse on 1000-row table written in each serialization gives back
    every value and mask.

    Reading starts with room for 512 rows, so this grows the result arrays and
    then trims them to the number of rows read.
    """
    values = np.ma.array(np.arange(1000.0), mask=np.arange(1000) % 7 == 0)
    buffer = io.BytesIO()
    Table({"a": values}).write(
        buffer, format="votable", tabledata_format=tabledata_format
    )
    buffer.seek(0)

    column = parse_single_table(buffer).array["a"]

    assert np.array_equal(column.mask, values.mask)
    assert np.array_equal(column.filled(-1), values.filled(-1))


@pytest.mark.parametrize("tabledata_format", ["tabledata", "binary", "binary2"])
def test_read_variable_length_column_longer_than_first_allocation(tabledata_format):
    """
    Test that parse on a 1000-row table with a variable-length int column gives
    back every row's values.
    """
    votable = VOTableFile()
    resource = Resource()
    votable.resources.append(resource)
    table = tree.TableElement(votable)
    resource.tables.append(table)
    table.fields.append(tree.Field(votable, name="v", datatype="int", arraysize="*"))
    table.create_arrays(1000)
    # Fill the column with a different number of values in each row
    expected = [list(range(i % 5)) for i in range(1000)]
    for i, values in enumerate(expected):
        table.array.data["v"][i] = np.ma.array(
            values, mask=np.zeros(len(values), bool), dtype=np.int32
        )
    buffer = io.BytesIO()
    votable.to_xml(buffer, tabledata_format=tabledata_format)
    buffer.seek(0)

    column = parse_single_table(buffer).array["v"]

    assert [list(values) for values in column] == expected


def _votable_with_nrows(tabledata_format, nrows):
    """
    Return the bytes of a 1000-row VOTable in *tabledata_format* whose TABLE
    element falsely says it has *nrows* rows.
    """
    values = np.ma.array(np.arange(1000.0), mask=np.arange(1000) % 7 == 0)
    buffer = io.BytesIO()
    Table({"a": values}).write(
        buffer, format="votable", tabledata_format=tabledata_format
    )
    content = buffer.getvalue().replace(b"<TABLE>", f'<TABLE nrows="{nrows}">'.encode())
    return content, values


@pytest.mark.parametrize("nrows", [1, 1000, 5000])
@pytest.mark.parametrize("tabledata_format", ["tabledata", "binary", "binary2"])
def test_read_table_with_nrows(tabledata_format, nrows):
    """
    Test that parse on a 1000-row table whose TABLE element has an nrows
    attribute of 1, 1000 or 5000 gives back exactly the 1000 values and masks.

    Reading starts with room for nrows rows, so a too-small value grows the
    result arrays many times, the correct value never resizes them, and a
    too-large value only trims them at the end.
    """
    content, values = _votable_with_nrows(tabledata_format, nrows)

    column = parse_single_table(io.BytesIO(content)).array["a"]

    assert np.array_equal(column.mask, values.mask)
    assert np.array_equal(column.filled(-1), values.filled(-1))


def test_read_bad_value_with_invalid_mask():
    """
    Test that parse_single_table with invalid="mask" on a TABLEDATA row whose
    middle cell is not an integer masks that cell and keeps the cells after it
    in their own columns.
    """
    content = b"""<?xml version="1.0"?>
<VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">
<RESOURCE><TABLE>
<FIELD name="a" datatype="int"/>
<FIELD name="b" datatype="int"/>
<FIELD name="c" datatype="int"/>
<DATA><TABLEDATA>
<TR><TD>1</TD><TD>bad</TD><TD>3</TD></TR>
<TR><TD>4</TD><TD>5</TD><TD>6</TD></TR>
</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>
"""
    array = parse_single_table(io.BytesIO(content), invalid="mask").array

    assert array.tolist() == [(1, None, 3), (4, 5, 6)]


def _fits_votable_bytes(stream_xml, *, extnum="1", fields=None):
    if fields is None:
        fields = (
            '<FIELD name="c1" datatype="int"/>\n'
            '<FIELD name="c2" datatype="char" arraysize="3"/>\n'
            '<FIELD name="c3" datatype="float"/>\n'
            '<FIELD name="c4" datatype="boolean"/>'
        )
    ext_attr = f' extnum="{extnum}"' if extnum is not None else ""
    return (
        '<?xml version="1.0" encoding="utf-8"?>\n'
        '<VOTABLE version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">\n'
        "  <RESOURCE>\n"
        "    <TABLE>\n"
        f"      {fields}\n"
        "      <DATA>\n"
        f"        <FITS{ext_attr}>\n"
        f"          {stream_xml}\n"
        "        </FITS>\n"
        "      </DATA>\n"
        "    </TABLE>\n"
        "  </RESOURCE>\n"
        "</VOTABLE>\n"
    ).encode()


def test_parse_fits_uri_and_relative_paths(tmp_path):
    """
    Test reading a VOTable with an external <FITS> stream via file:///,
    file://, and relative file: URIs for both Path and str sources.
    """
    fits_src = Path(get_pkg_data_filename("data/tb.fits")).resolve()
    fits_dst = tmp_path / "tb.fits"
    shutil.copy(fits_src, fits_dst)

    with fits.open(fits_src) as hdul:
        expected = hdul[1].data.copy()

    # Absolute file:/// URI and Windows-style file:// path
    for href in (fits_dst.as_uri(), f"file://{fits_dst}"):
        content = _fits_votable_bytes(f'<STREAM href="{href}"/>')
        table = parse_single_table(io.BytesIO(content))
        assert np.array_equal(table.array, expected)

    # Relative file: URI resolved relative to the VOTable file (Path and str)
    vot_path = tmp_path / "fits_ref.xml"
    vot_path.write_bytes(_fits_votable_bytes('<STREAM href="file:tb.fits"/>'))
    for source in (vot_path, str(vot_path)):
        table = parse_single_table(source)
        assert np.array_equal(table.array, expected)

    # Converting to an Astropy Table preserves scaled and logical values, and
    # setting format="fits" explicitly is rejected.
    votable = parse(vot_path)
    tbl = votable.get_first_table().to_table()
    assert tbl["c1"].tolist() == [1, 2]
    assert tbl["c4"].tolist() == [False, True]
    with pytest.raises(NotImplementedError, match="fits format"):
        votable.get_first_table().format = "fits"


@pytest.mark.parametrize("encoding", ["gzip", "base64"])
def test_parse_fits_encodings(tmp_path, encoding):
    """Test reading gzip- and base64-encoded external <FITS> streams."""
    fits_src = Path(get_pkg_data_filename("data/tb.fits")).resolve()
    raw = fits_src.read_bytes()
    with fits.open(fits_src) as hdul:
        expected = hdul[1].data.copy()

    encoded_path = tmp_path / f"tb.fits.{encoding}"
    if encoding == "gzip":
        encoded_path.write_bytes(gzip.compress(raw))
    else:
        encoded_path.write_bytes(base64.b64encode(raw))

    content = _fits_votable_bytes(
        f'<STREAM href="{encoded_path.as_uri()}" encoding="{encoding}"/>'
    )
    table = parse_single_table(io.BytesIO(content))
    assert np.array_equal(table.array, expected)


def test_parse_fits_dtype_mismatch_and_match(tmp_path):
    """
    Test W19 warning/exception on FIELD vs FITS dtype mismatch, and no warning
    when dtypes match.
    """
    fits_path = tmp_path / "u8.fits"
    fits.BinTableHDU.from_columns(
        [fits.Column(name="val", format="B", array=np.array([1, 2, 3], dtype=np.uint8))]
    ).writeto(fits_path)

    matching_xml = _fits_votable_bytes(
        f'<STREAM href="{fits_path.as_uri()}"/>',
        fields='<FIELD name="val" datatype="unsignedByte"/>',
    )
    table = parse_single_table(io.BytesIO(matching_xml), verify="exception")
    assert table.array["val"].tolist() == [1, 2, 3]

    mismatched_xml = _fits_votable_bytes(
        f'<STREAM href="{fits_path.as_uri()}"/>',
        fields='<FIELD name="val" datatype="double"/>',
    )
    with pytest.warns(W19):
        parse_single_table(io.BytesIO(mismatched_xml), verify="warn")
    with pytest.raises(W19):
        parse_single_table(io.BytesIO(mismatched_xml), verify="exception")


def test_parse_fits_errors(tmp_path):
    """Test error handling for invalid <FITS> and <STREAM> attributes."""
    fits_src = Path(get_pkg_data_filename("data/tb.fits")).resolve()

    # Missing <STREAM> element
    with pytest.raises(NotImplementedError, match="http, ftp or file"):
        parse_single_table(io.BytesIO(_fits_votable_bytes("")))

    # Unsupported URI scheme
    with pytest.raises(NotImplementedError, match="http, ftp or file"):
        parse_single_table(
            io.BytesIO(_fits_votable_bytes('<STREAM href="s3://bucket/tb.fits"/>'))
        )

    # Unknown encoding
    with pytest.raises(NotImplementedError, match="Unknown encoding type"):
        parse_single_table(
            io.BytesIO(
                _fits_votable_bytes(
                    f'<STREAM href="{fits_src.as_uri()}" encoding="lz4"/>'
                )
            )
        )

    # Invalid extnum
    for bad_extnum in ("-1", "abc"):
        with pytest.raises(E17):
            parse_single_table(
                io.BytesIO(
                    _fits_votable_bytes(
                        f'<STREAM href="{fits_src.as_uri()}"/>', extnum=bad_extnum
                    )
                ),
                verify="exception",
            )

    # Missing external file raises URLError cleanly (both file:/// and relative
    # file: when the VOTable has no filename in config)
    missing_uri = (tmp_path / "does_not_exist.fits").as_uri()
    for href in (missing_uri, "file:does_not_exist.fits"):
        with pytest.raises(OSError):
            parse_single_table(
                io.BytesIO(_fits_votable_bytes(f'<STREAM href="{href}"/>'))
            )

    # Selecting columns is not supported for FITS serialization
    with pytest.raises(NotImplementedError):
        parse_single_table(
            io.BytesIO(_fits_votable_bytes(f'<STREAM href="{fits_src.as_uri()}"/>')),
            columns=["c1"],
        )
