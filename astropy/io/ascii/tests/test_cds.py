# Licensed under a 3-clause BSD style license - see LICENSE.rst

"""
This module tests some methods related to ``CDS`` format
reader/writer.
Requires `pyyaml <https://pyyaml.org/>`_ to be installed.
"""

import re
from io import StringIO
from typing import Literal, TypedDict

import numpy as np
import pytest
from numpy.testing import assert_allclose

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import ascii
from astropy.io.ascii.mrt import (
    _ColumnType,
    _Explanation,
    _Limits,
    _NullExpression,
)
from astropy.table import Column, MaskedColumn, QTable, Table
from astropy.time import Time
from astropy.units import Quantity
from astropy.utils.data import get_pkg_data_filename
from astropy.utils.exceptions import AstropyDeprecationWarning, AstropyWarning
from astropy.utils.masked import Masked


class TestLimits:
    @pytest.mark.parametrize(
        "expr, tp, expected",
        [
            ("[]", int, (None, None)),
            ("[/]", int, (None, None)),
            ("[,]", int, (None, None)),
            ("[]", float, (None, None)),
            ("[/]", float, (None, None)),
            ("[,]", float, (None, None)),
            ("[-1/0]", int, (-1, 0)),
            ("[-1/]", int, (-1, None)),
            ("[-1,]", int, (-1, None)),
            ("[/1]", int, (None, 1)),
            ("[,1]", int, (None, 1)),
            ("[-1,0]", int, (-1, 0)),
            ("[-1.0/0.0]", float, (-1.0, 0.0)),
            ("[-0/1]", int, (0, 1)),
            ("[+0/1]", int, (0, 1)),
            ("[0/+1]", int, (0, 1)),
            ("[0./1]", float, (0.0, 1.0)),
            ("[-0.0/1.0]", float, (0.0, 1.0)),
            ("[0./+1.0]", float, (0.0, 1.0)),
            ("[-1.02/3.004]", float, (-1.02, 3.004)),
            ("[-1e2/+3e4]", float, (-100.0, 30_000.0)),
        ],
    )
    def test_valid_numerical_ranges[T: (int, float)](
        self,
        expr: str,
        tp: type[T],
        expected: tuple[T | None, T | None],
        subtests: pytest.Subtests,
    ) -> None:
        # test case consistency check
        assert expected[0] is None or type(expected[0]) is tp
        assert expected[1] is None or type(expected[1]) is tp

        L = _Limits.from_str(expr)

        nr = L.as_numerical_range(tp)
        assert (nr.lo, nr.hi) == expected

        with subtests.test("lo"):
            assert expected[0] is None or type(nr.lo) is tp
        with subtests.test("hi"):
            assert expected[1] is None or type(nr.hi) is tp

    @pytest.mark.parametrize("expr", ["", " ", "[", "]", "{1/2}"])
    def test_invalid_examples(self, expr: str) -> None:
        with pytest.raises(
            ValueError, match=re.escape(f"invalid limits expression {expr!r}")
        ):
            _Limits.from_str(expr)


class NullKwargs(TypedDict, total=False):
    flag: Literal["?", "!"] | None
    value: str


class TestNull:
    @pytest.mark.parametrize(
        "expr, nkws",
        [
            ("!", dict(flag="!")),
            ("?", dict(flag="?")),
            ("?=1", dict(flag="?", value="1")),
            ("?=-1e6", dict(flag="?", value="-1e6")),
        ],
    )
    def test_stable_roundtrip(
        self, expr: str, nkws: NullKwargs, subtests: pytest.Subtests
    ) -> None:
        expected = _NullExpression(**nkws)
        with subtests.test("forward"):
            assert _NullExpression.from_str(expr) == expected
        with subtests.test("backward"):
            assert expected.export() == expr

    @pytest.mark.parametrize(
        "expr, nkws",
        [
            ('?="1"', dict(flag="?", value="1")),
            ("?=-1e6", dict(flag="?", value="-1e6")),
            ("?=+99.00", dict(flag="?", value="+99.00")),
        ],
    )
    def test_valid_example(self, expr: str, nkws: NullKwargs) -> None:
        expected = _NullExpression(**nkws)
        assert _NullExpression.from_str(expr) == expected

    @pytest.mark.parametrize("expr", [" ", "??", " ?", "? ", "!!", "?!", "!?", "!=1"])
    def test_invalid_examples(self, expr: str) -> None:
        with pytest.raises(
            ValueError, match=re.escape(f"invalid null expression {expr!r}")
        ):
            _NullExpression.from_str(expr)


class ExplanationKwargs(TypedDict, total=False):
    limits: _Limits
    null: _NullExpression
    body: str | None


MISSING_BODY_WARNING = (
    r"^Explanation body is missing \(could be empty or pure whitespace\)\. "
    r"This is deprecated since astropy 9\.0\.0 and will be rejected in a future version\.$"
)


class TestDescription:
    def test_init_defaults(self) -> None:
        with pytest.warns(AstropyDeprecationWarning, match=MISSING_BODY_WARNING):
            exp = _Explanation()
        assert exp.body is None
        assert exp.limits is None
        assert exp.null is None

    @pytest.mark.parametrize("body", ["", " ", "\t", " \t ", "\t \t"])
    def test_empty_body(self, body: str) -> None:
        with pytest.warns(AstropyDeprecationWarning, match=MISSING_BODY_WARNING):
            exp = _Explanation.from_str(body)
        assert exp.body is None

    def test_multiline_body(self) -> None:
        body = "a\nb\nc"
        e1 = _Explanation(body=body)
        assert e1.body == body.replace("\n", " ")
        e2 = _Explanation.from_str(body)
        assert e2 == e1

    @pytest.mark.parametrize("of", ["+", "+=", "-", "-="])
    def test_valid_order_flag(self, of: Literal["+", "+=", "-", "-="]) -> None:
        with pytest.raises(
            ValueError,
            match=re.escape(
                f"setting an order flag (found {of!r}) "
                r"is not allowed without a limit block."
            ),
        ):
            _Explanation(order_flag=of, body="body")

        exp = _Explanation(
            limits=_Limits(opener="[", closer="]", content=""),
            order_flag=of,
            body="body",
        )
        assert exp.order_flag == of

    @pytest.mark.parametrize("of", ["", " ", "++", "--", "=", "=+", "=-"])
    def test_invalid_order_flag(self, of: str) -> None:
        with pytest.raises(ValueError, match=re.escape(f"invalid order flag {of!r}")):
            _Explanation(order_flag=of, body="body")  # type: ignore[arg-type] # ty: ignore[invalid-argument-type]

    @pytest.mark.parametrize("body", ["[]", "[[", "]]", "][", "[body]", "[Fe/H]"])
    def test_unlikely_to_roundtrip(self, body: str) -> None:
        with pytest.warns(
            AstropyDeprecationWarning,
            match=(
                r"Explanation object doesn't appear stable to export/import "
                r"roundtrips\. This may indicate misuse of special characters\. "
            ),
        ):
            _Explanation(body=body)

    @pytest.mark.filterwarnings("ignore:Explanation body is missing")
    @pytest.mark.parametrize(
        "s, dkw",
        [
            ("", {}),
            ("[1/2[", dict(limits=_Limits.from_str("[1/2["))),
            ("?", dict(null=_NullExpression(flag="?"))),
            ("!", dict(null=_NullExpression(flag="!"))),
            ("[] -=", dict(order_flag="-=", limits=_Limits.from_str("[]"))),
            ("body", dict(body="body")),
            (
                "]1/2] ?",
                dict(limits=_Limits.from_str("]1/2]"), null=_NullExpression(flag="?")),
            ),
            (
                "[1/2] body",
                dict(limits=_Limits.from_str("[1/2]"), body="body"),
            ),
            ("? body", dict(null=_NullExpression(flag="?"), body="body")),
            (
                "[1/2] ?=0 += body",
                dict(
                    limits=_Limits.from_str("[1/2]"),
                    null=_NullExpression(flag="?", value="0"),
                    order_flag="+=",
                    body="body",
                ),
            ),
        ],
    )
    def test_stable_roundtrip(
        self,
        s: str,
        dkw: ExplanationKwargs,
        subtests: pytest.Subtests,
    ) -> None:
        d = _Explanation(**dkw)
        with subtests.test("forward"):
            assert _Explanation.from_str(s) == d
        with subtests.test("backward"):
            assert d.constrained_to(_ColumnType.INTEGER).export() == s

    @pytest.mark.filterwarnings("ignore:Explanation body is missing")
    @pytest.mark.parametrize(
        "s, expected_kw",
        [
            (" [1/2]", dict(limits=_Limits.from_str("[1/2]"))),
            ("[1/2] ", dict(limits=_Limits.from_str("[1/2]"))),
            (" [1/2] ", dict(limits=_Limits.from_str("[1/2]"))),
            (" ?", dict(null=_NullExpression(flag="?"))),
            ("? ", dict(null=_NullExpression(flag="?"))),
            (" ? ", dict(null=_NullExpression(flag="?"))),
            ("body\t", dict(body="body")),
            ("\tbody", dict(body="body")),
            ("\tbody\t", dict(body="body")),
            (
                "[1/2]?",
                dict(limits=_Limits.from_str("[1/2]"), null=_NullExpression(flag="?")),
            ),
            ("[1/2]body", dict(limits=_Limits.from_str("[1/2]"), body="body")),
            (
                "[1/2]?body",
                dict(
                    limits=_Limits.from_str("[1/2]"),
                    null=_NullExpression(flag="?"),
                    body="body",
                ),
            ),
            (
                "[1/2] ?body",
                dict(
                    limits=_Limits.from_str("[1/2]"),
                    null=_NullExpression(flag="?"),
                    body="body",
                ),
            ),
            (
                "[1/2] ? body",
                dict(
                    limits=_Limits.from_str("[1/2]"),
                    null=_NullExpression(flag="?"),
                    body="body",
                ),
            ),
            ("?body", dict(null=_NullExpression(flag="?"), body="body")),
            ("?  body", dict(null=_NullExpression(flag="?"), body="body")),
            ("?\tbody", dict(null=_NullExpression(flag="?"), body="body")),
            ("?\nbody", dict(null=_NullExpression(flag="?"), body="body")),
        ],
    )
    def test_from_str(self, s: str, expected_kw: ExplanationKwargs) -> None:
        expected = _Explanation(**expected_kw)
        assert _Explanation.from_str(s) == expected


test_dat = [
    "names e d s i",
    "HD81809 1E-7 22.25608 +2 67",
    "HD103095 -31.6e5 +27.2500 -9E34 -30",
]


def test_roundtrip_mrt_table():
    """
    Tests whether or not the CDS writer can roundtrip a table,
    i.e. read a table to ``Table`` object and write it exactly
    as it is back to a file. Since, presently CDS uses a
    MRT format template while writing, only the Byte-By-Byte
    and the data section of the table can be compared between
    original and the newly written table.

    Further, the CDS Reader does not have capability to recognize
    column format from the header of a CDS/MRT table, so this test
    can work for a limited set of simple tables, which don't have
    whitespaces in the column values or mix-in columns. Because of
    this the written table output cannot be directly matched with
    the original file and have to be checked against a list of lines.
    Masked columns are read properly though, and thus are being tested
    during round-tripping.

    The difference between ``cdsFunctional2.dat`` file and ``exp_output``
    is the following:
        * Metadata is different because MRT template is used for writing.
        * Spacing between ``Label`` and ``Explanations`` column in the
            Byte-By-Byte.
        * Units are written as ``[cm.s-2]`` and not ``[cm/s2]``, since both
            are valid according to CDS/MRT standard.
    """
    exp_output = [
        "================================================================================",
        "Byte-by-byte Description of file: table.dat",
        "--------------------------------------------------------------------------------",
        " Bytes Format Units  Label     Explanations",
        "--------------------------------------------------------------------------------",
        " 1- 7  A7       ---    ID       Star ID                    ",
        " 9-12  I4       K      Teff     Effective temperature      ",
        "14-17  F4.2   [cm.s-2] logg     Surface gravity            ",
        "19-22  F4.2     km.s-1 vturb    Micro-turbulence velocity  ",
        "24-28  F5.2     [-]    [Fe/H]   Metallicity                ",
        "30-33  F4.2     [-]    e_[Fe/H] ? rms uncertainty on [Fe/H]",
        "--------------------------------------------------------------------------------",
        "Notes:",
        "--------------------------------------------------------------------------------",
        "S05-5   4337 0.77 1.80 -2.07     ",
        "S08-229 4625 1.23 1.23 -1.50     ",
        "S05-10  4342 0.91 1.82 -2.11 0.14",
        "S05-47  4654 1.28 1.74 -1.64 0.16",
    ]
    dat = get_pkg_data_filename(
        "data/cdsFunctional2.dat", package="astropy.io.ascii.tests"
    )
    t = Table.read(dat, format="ascii.mrt")
    out = StringIO()
    t.write(out, format="ascii.mrt")
    lines = out.getvalue().splitlines()
    i_bbb = lines.index("=" * 80)
    lines = lines[i_bbb:]  # Select Byte-By-Byte section and later lines.
    assert lines == exp_output


def test_write_byte_by_byte_units():
    t = ascii.read(test_dat)
    col_units = [None, u.C, u.kg, u.m / u.s, u.year]
    t._set_column_attribute("unit", col_units)
    # Add a column with magnitude units.
    # Note that magnitude has to be assigned for each value explicitly.
    t["magnitude"] = [u.Magnitude(25), u.Magnitude(-9)]
    col_units.append(u.mag)
    out = StringIO()
    t.write(out, format="ascii.mrt")
    # Read written table.
    columns = ascii.read(out.getvalue(), format="cds").itercols()
    assert [col.unit for col in columns] == col_units


def test_write_readme_with_default_options():
    exp_output = [
        "Title:",
        "Authors:",
        "Table:",
        "================================================================================",
        "Byte-by-byte Description of file: table.dat",
        "--------------------------------------------------------------------------------",
        " Bytes Format Units  Label     Explanations",
        "--------------------------------------------------------------------------------",
        " 1- 8  A8     ---    names   Description of names",
        "10-14  E5.1   ---    e       Description of e    ",
        "16-23  F8.5   ---    d       Description of d    ",
        "25-31  E7.1   ---    s       Description of s    ",
        "33-35  I3     ---    i       Description of i    ",
        "--------------------------------------------------------------------------------",
        "Notes:",
        "--------------------------------------------------------------------------------",
        "HD81809  1e-07  22.25608   2e+00  67",
        "HD103095 -3e+06 27.25000  -9e+34 -30",
    ]
    t = ascii.read(test_dat)
    out = StringIO()
    t.write(out, format="ascii.mrt")
    assert out.getvalue().splitlines() == exp_output


def test_write_empty_table():
    out = StringIO()
    with pytest.raises(NotImplementedError):
        Table().write(out, format="ascii.mrt")


def test_write_NullExpression_data_values():
    exp_output = [
        "HD81809  1e-07  22.25608  2.0e+00  67",
        "HD103095 -3e+06 27.25000 -9.0e+34 -30",
        "Sun                       5.3e+27    ",
    ]
    t = ascii.read(test_dat)
    t.add_row(
        ["Sun", "3.25", "0", "5.3e27", "2"], mask=[False, True, True, False, True]
    )
    out = StringIO()
    t.write(out, format="ascii.mrt")
    lines = out.getvalue().splitlines()
    i_secs = [i for i, s in enumerate(lines) if s.startswith(("------", "======="))]
    lines = lines[i_secs[-1] + 1 :]  # Last section is the data.
    assert lines == exp_output


@pytest.mark.parametrize(
    "val",
    [float("nan"), np.nan, float("+inf"), np.inf, float("-inf"), -np.inf],
)
def test_write_non_finite_values_to_mrt(val):
    # see https://github.com/astropy/astropy/issues/17840
    out = StringIO()
    data = {"A": [0, val], "B": [val, 1]}
    t = Table(data)
    expected = (
        r"^The following columns contain NaNs or infs, "
        r"which are not allowed in MRT\: {columns}\n"
        r"Mask these values to write them as null \(blank\) entries\.$"
    )
    with pytest.raises(ValueError, match=expected.format(columns="A, B")):
        t.write(out, format="ascii.mrt")

    t_ma_a = Table(
        data={
            "A": MaskedColumn(data["A"], mask=[False, True]),
            "B": data["B"],
        }
    )
    with pytest.raises(ValueError, match=expected.format(columns="B")):
        t_ma_a.write(out, format="ascii.mrt")

    t_ma_b = Table(
        data={
            "A": data["A"],
            "B": MaskedColumn(data["B"], mask=[True, False]),
        }
    )
    with pytest.raises(ValueError, match=expected.format(columns="A")):
        t_ma_b.write(out, format="ascii.mrt")

    t_ma = Table(
        data={
            "A": MaskedColumn(data["A"], mask=[False, True]),
            "B": MaskedColumn(data["B"], mask=[True, False]),
        }
    )
    t_ma.write(out, format="ascii.mrt")
    assert out.getvalue().splitlines()[-2:] == [
        "0.0    ",
        "    1.0",
    ]


def test_write_byte_by_byte_for_masked_column(subtests: pytest.Subtests) -> None:
    """
    This test differs from the ``test_write_NullExpression_data_values``
    above in that it tests the column value limits in the Byte-By-Byte
    description section for columns whose values are masked.
    It also checks the description for columns with same values.
    """
    exp_output = [
        "================================================================================",
        "Byte-by-byte Description of file: table.dat",
        "--------------------------------------------------------------------------------",
        " Bytes Format Units  Label     Explanations",
        "--------------------------------------------------------------------------------",
        " 1- 8  A8     ---    names   Description of names",
        "10-14  E5.1   ---    e       ? Description of e  ",
        "16-17  F2.0   ---    d       ? Description of d  ",
        "19-25  E7.1   ---    s       Description of s    ",
        "27-29  I3     ---    i       Description of i    ",
        "31-33  F3.1   ---    sameF   Description of sameF",
        "35-36  I2     ---    sameI   Description of sameI",
        "--------------------------------------------------------------------------------",
        "Notes:",
        "--------------------------------------------------------------------------------",
        "HD81809  1e-07    2e+00  67 5.0 20",
        "HD103095         -9e+34 -30 5.0 20",
    ]
    t = ascii.read(test_dat)
    t.add_column([5.0, 5.0], name="sameF")
    t.add_column([20, 20], name="sameI")
    t["e"] = MaskedColumn(t["e"], mask=[False, True])
    t["d"] = MaskedColumn(t["d"], mask=[True, True])
    out = StringIO()
    t.write(out, format="ascii.mrt")
    lines = out.getvalue().splitlines()
    i_bbb = lines.index("=" * 80)
    lines = lines[i_bbb:]  # Select Byte-By-Byte section and later lines.

    with subtests.test("check output"):
        assert lines == exp_output

    with subtests.test("inconsistent null flag"):
        t["e"].description = "! no nulls allowed"
        with pytest.raises(RuntimeError, match=r"^$"):  # placeholder match
            t.write(StringIO(), format="ascii.mrt")
        t["e"].description = None

    with subtests.test("column with explicit null value"):
        t["e"].description = "?=15 with null-value"
        out2 = StringIO()
        t.write(out2, format="ascii.mrt")
        assert t["e"].description in out2.getvalue()


# Coordinates of ASASSN-15lh
_coord = SkyCoord(330.564375, -61.65961111, unit=u.deg)
# Coordinates of ASASSN-14li
_coordp = SkyCoord(192.06343503, 17.77402684, unit=u.deg)


@pytest.mark.parametrize(
    "col, exp_output",
    [
        pytest.param(
            # Generic coordinate column
            Column([_coord, _coordp]),
            [
                "================================================================================",
                "Byte-by-byte Description of file: table.dat",
                "--------------------------------------------------------------------------------",
                " Bytes Format Units  Label     Explanations",
                "--------------------------------------------------------------------------------",
                " 1- 8  A8     ---    names   Description of names    ",
                "10-14  E5.1   ---    e       Description of e        ",
                "16-23  F8.5   ---    d       Description of d        ",
                "25-31  E7.1   ---    s       Description of s        ",
                "33-35  I3     ---    i       Description of i        ",
                "37-39  F3.1   ---    sameF   Description of sameF    ",
                "41-42  I2     ---    sameI   Description of sameI    ",
                "44-45  I2     h      RAh     Right Ascension (hour)  ",
                "47-48  I2     min    RAm     Right Ascension (minute)",
                "50-62  F13.10 s      RAs     Right Ascension (second)",
                "   64  A1     ---    DE-     Sign of Declination     ",
                "65-66  I2     deg    DEd     Declination (degree)    ",
                "68-69  I2     arcmin DEm     Declination (arcmin)    ",
                "71-82  F12.9  arcsec DEs     Declination (arcsec)    ",
                "--------------------------------------------------------------------------------",
                "Notes:",
                "--------------------------------------------------------------------------------",
                "HD81809  1e-07  22.25608   2e+00  67 5.0 20 22 02 15.4500000000 -61 39 34.599996000",
                "HD103095 -3e+06 27.25000  -9e+34 -30 5.0 20 12 48 15.2244072000 +17 46 26.496624000",
            ],
            id="generic",
        ),
        pytest.param(
            # Coordinate column with positive DEC
            _coordp,
            [
                "================================================================================",
                "Byte-by-byte Description of file: table.dat",
                "--------------------------------------------------------------------------------",
                " Bytes Format Units  Label     Explanations",
                "--------------------------------------------------------------------------------",
                " 1- 8  A8     ---    names   Description of names    ",
                "10-14  E5.1   ---    e       Description of e        ",
                "16-23  F8.5   ---    d       Description of d        ",
                "25-31  E7.1   ---    s       Description of s        ",
                "33-35  I3     ---    i       Description of i        ",
                "37-39  F3.1   ---    sameF   Description of sameF    ",
                "41-42  I2     ---    sameI   Description of sameI    ",
                "44-45  I2     h      RAh     Right Ascension (hour)  ",
                "47-48  I2     min    RAm     Right Ascension (minute)",
                "50-62  F13.10 s      RAs     Right Ascension (second)",
                "   64  A1     ---    DE-     Sign of Declination     ",
                "65-66  I2     deg    DEd     Declination (degree)    ",
                "68-69  I2     arcmin DEm     Declination (arcmin)    ",
                "71-82  F12.9  arcsec DEs     Declination (arcsec)    ",
                "--------------------------------------------------------------------------------",
                "Notes:",
                "--------------------------------------------------------------------------------",
                "HD81809  1e-07  22.25608   2e+00  67 5.0 20 12 48 15.2244072000 +17 46 26.496624000",
                "HD103095 -3e+06 27.25000  -9e+34 -30 5.0 20 12 48 15.2244072000 +17 46 26.496624000",
            ],
            id="positive_de",
        ),
        pytest.param(
            # Galactic coordinates
            _coord.galactic,
            [
                "================================================================================",
                "Byte-by-byte Description of file: table.dat",
                "--------------------------------------------------------------------------------",
                " Bytes Format Units  Label     Explanations",
                "--------------------------------------------------------------------------------",
                " 1- 8  A8     ---    names   Description of names",
                "10-14  E5.1   ---    e       Description of e    ",
                "16-23  F8.5   ---    d       Description of d    ",
                "25-31  E7.1   ---    s       Description of s    ",
                "33-35  I3     ---    i       Description of i    ",
                "37-39  F3.1   ---    sameF   Description of sameF",
                "41-42  I2     ---    sameI   Description of sameI",
                "44-59  F16.12 deg    GLON    Galactic Longitude  ",
                "61-76  F16.12 deg    GLAT    Galactic Latitude   ",
                "--------------------------------------------------------------------------------",
                "Notes:",
                "--------------------------------------------------------------------------------",
                "HD81809  1e-07  22.25608   2e+00  67 5.0 20 330.071639591690 -45.548080484609",
                "HD103095 -3e+06 27.25000  -9e+34 -30 5.0 20 330.071639591690 -45.548080484609",
            ],
            id="galactic",
        ),
        pytest.param(
            # Ecliptic coordinates
            _coord.geocentrictrueecliptic,
            [
                "================================================================================",
                "Byte-by-byte Description of file: table.dat",
                "--------------------------------------------------------------------------------",
                " Bytes Format Units  Label     Explanations",
                "--------------------------------------------------------------------------------",
                " 1- 8  A8     ---    names   Description of names                       ",
                "10-14  E5.1   ---    e       Description of e                           ",
                "16-23  F8.5   ---    d       Description of d                           ",
                "25-31  E7.1   ---    s       Description of s                           ",
                "33-35  I3     ---    i       Description of i                           ",
                "37-39  F3.1   ---    sameF   Description of sameF                       ",
                "41-42  I2     ---    sameI   Description of sameI                       ",
                "44-59  F16.12 deg    ELON    Ecliptic Longitude (geocentrictrueecliptic)",
                "61-76  F16.12 deg    ELAT    Ecliptic Latitude (geocentrictrueecliptic) ",
                "--------------------------------------------------------------------------------",
                "Notes:",
                "--------------------------------------------------------------------------------",
                "HD81809  1e-07  22.25608   2e+00  67 5.0 20 306.224208650096 -45.621789850825",
                "HD103095 -3e+06 27.25000  -9e+34 -30 5.0 20 306.224208650096 -45.621789850825",
            ],
            id="ecliptic",
        ),
    ],
)
def test_write_coord_cols(col, exp_output):
    """
    There can only be one such coordinate column in a single table,
    because division of columns into individual component columns requires
    iterating over the table columns, which will have to be done again
    if additional such coordinate columns are present.
    """
    t = ascii.read(test_dat)
    t.add_column([5.0, 5.0], name="sameF")
    t.add_column([20, 20], name="sameI")

    t["coord"] = col
    out = StringIO()
    t.write(out, format="ascii.mrt")
    lines = out.getvalue().splitlines()
    i_bbb = lines.index("=" * 80)
    lines = lines[i_bbb:]  # Select Byte-By-Byte section and later lines.
    # Check the written table.
    assert lines == exp_output

    # Check if the original table columns remains unmodified.
    assert t.colnames == ["names", "e", "d", "s", "i", "sameF", "sameI", "coord"]


def test_write_coord_cols_declination_sign():
    """
    The sign of declination is kept for -1 deg < Dec < 0 deg, where the integer
    degrees are zero. Regression test for #21170.

    The table read back, which has separate ``DE-`` and ``DEd`` columns, can also be
    written to MRT again, giving the same values.
    """
    decs = ["-0d17m56.7s", "+0d17m56.7s", "-0d00m30s", "0d", "-1d", "+1d", "-12d34m56s"]
    t = Table({"name": ["a", "b", "c", "d", "e", "f", "g"]})
    t["coord"] = SkyCoord("5h32m00.4s", decs)
    out = StringIO()
    t.write(out, format="ascii.mrt")
    lines = out.getvalue().splitlines()
    assert lines[-len(decs) - 7 : -len(decs) - 3] == [
        "   23  A1     ---    DE-     Sign of Declination     ",
        "24-25  I2     deg    DEd     Declination (degree)    ",
        "27-28  I2     arcmin DEm     Declination (arcmin)    ",
        "30-41  F12.9  arcsec DEs     Declination (arcsec)    ",
    ]
    assert lines[-len(decs) :] == [
        "a  5 32 00.4000000000 -00 17 56.700000000",
        "b  5 32 00.4000000000 +00 17 56.700000000",
        "c  5 32 00.4000000000 -00 00 30.000000000",
        "d  5 32 00.4000000000 +00 00 00.000000000",
        "e  5 32 00.4000000000 -01 00 00.000000000",
        "f  5 32 00.4000000000 +01 00 00.000000000",
        "g  5 32 00.4000000000 -12 34 56.000000000",
    ]

    t2 = ascii.read(out.getvalue(), format="mrt")
    assert list(t2["DE-"]) == ["-", "+", "-", "+", "-", "+", "-"]
    assert list(t2["DEd"]) == [0, 0, 0, 0, 1, 1, 12]
    assert list(t2["DEm"]) == [17, 17, 0, 0, 0, 0, 34]
    assert_allclose(t2["DEs"], [56.7, 56.7, 30, 0, 0, 0, 56])

    # Write the table with separate sign and degrees columns back to MRT.
    out2 = StringIO()
    t2.write(out2, format="ascii.mrt")
    lines = out2.getvalue().splitlines()
    assert lines[-len(decs) - 7 : -len(decs) - 3] == [
        "   12  A1     ---    DE-     Sign of Declination     ",
        "13-14  I2     deg    DEd     Declination (degree)    ",
        "16-17  I2     arcmin DEm     Declination (arcmin)    ",
        "19-22  F4.1   arcsec DEs     Declination (arcsec)    ",
    ]
    assert lines[-len(decs) :] == [
        "a 5 32 0.4 - 0 17 56.7",
        "b 5 32 0.4 + 0 17 56.7",
        "c 5 32 0.4 - 0  0 30.0",
        "d 5 32 0.4 + 0  0  0.0",
        "e 5 32 0.4 - 1  0  0.0",
        "f 5 32 0.4 + 1  0  0.0",
        "g 5 32 0.4 -12 34 56.0",
    ]

    t3 = ascii.read(out2.getvalue(), format="mrt")
    assert t3.colnames == t2.colnames
    for name in t2.colnames:
        assert np.all(t3[name] == t2[name])


def test_write_byte_by_byte_bytes_col_format():
    """
    Tests the alignment of Byte counts with respect to hyphen
    in the Bytes column of Byte-By-Byte. The whitespace around the
    hyphen is govered by the number of digits in the total Byte
    count. Single Byte columns should have a single Byte count
    without the hyphen.
    """
    exp_output = [
        "================================================================================",
        "Byte-by-byte Description of file: table.dat",
        "--------------------------------------------------------------------------------",
        " Bytes Format Units  Label     Explanations",
        "--------------------------------------------------------------------------------",
        " 1- 8  A8     ---    names         Description of names        ",
        "10-21  E12.6  ---    e             Description of e            ",
        "23-30  F8.5   ---    d             Description of d            ",
        "32-38  E7.1   ---    s             Description of s            ",
        "40-42  I3     ---    i             Description of i            ",
        "44-46  F3.1   ---    sameF         Description of sameF        ",
        "48-49  I2     ---    sameI         Description of sameI        ",
        "   51  I1     ---    singleByteCol Description of singleByteCol",
        "53-54  I2     h      RAh           Right Ascension (hour)      ",
        "56-57  I2     min    RAm           Right Ascension (minute)    ",
        "59-71  F13.10 s      RAs           Right Ascension (second)    ",
        "   73  A1     ---    DE-           Sign of Declination         ",
        "74-75  I2     deg    DEd           Declination (degree)        ",
        "77-78  I2     arcmin DEm           Declination (arcmin)        ",
        "80-91  F12.9  arcsec DEs           Declination (arcsec)        ",
        "--------------------------------------------------------------------------------",
    ]
    t = ascii.read(test_dat)
    t.add_column([5.0, 5.0], name="sameF")
    t.add_column([20, 20], name="sameI")
    t["coord"] = SkyCoord(330.564375, -61.65961111, unit=u.deg)
    t["singleByteCol"] = [2, 2]
    t["e"].format = ".5E"
    out = StringIO()
    t.write(out, format="ascii.mrt")
    lines = out.getvalue().splitlines()
    i_secs = [i for i, s in enumerate(lines) if s.startswith(("------", "======="))]
    # Select only the Byte-By-Byte section.
    lines = lines[i_secs[0] : i_secs[-2]]
    lines.append("-" * 80)  # Append a separator line.
    assert lines == exp_output


def test_write_byte_by_byte_wrapping():
    """
    Test line wrapping in the description column of the
    Byte-By-Byte section of the ReadMe.
    """
    exp_output = """\
================================================================================
Byte-by-byte Description of file: table.dat
--------------------------------------------------------------------------------
 Bytes Format Units  Label     Explanations
--------------------------------------------------------------------------------
 1- 8  A8     ---    thisIsALongColumnLabel This is a tediously long
                                           description. But they do sometimes
                                           have them. Better to put extra
                                           details in the notes. This is a
                                           tediously long description. But they
                                           do sometimes have them. Better to put
                                           extra details in the notes.
10-14  E5.1   ---    e                      Description of e
16-23  F8.5   ---    d                      Description of d
--------------------------------------------------------------------------------
"""
    t = ascii.read(test_dat)
    t.remove_columns(["s", "i"])
    description = (
        "This is a tediously long description."
        " But they do sometimes have them."
        " Better to put extra details in the notes. "
    )
    t["names"].description = description * 2
    t["names"].name = "thisIsALongColumnLabel"
    out = StringIO()
    t.write(out, format="ascii.mrt")
    lines = out.getvalue().splitlines()
    i_secs = [i for i, s in enumerate(lines) if s.startswith(("------", "======="))]
    # Select only the Byte-By-Byte section.
    lines = lines[i_secs[0] : i_secs[-2]]
    lines.append("-" * 80)  # Append a separator line.
    assert lines == exp_output.splitlines()


def test_write_mixin_and_broken_cols():
    """
    Tests conversion to string values for ``mix-in`` columns other than
    ``SkyCoord`` and for columns with only partial ``SkyCoord`` values.
    """
    exp_output = [
        "================================================================================",
        "Byte-by-byte Description of file: table.dat",
        "--------------------------------------------------------------------------------",
        " Bytes Format Units  Label     Explanations",
        "--------------------------------------------------------------------------------",
        "  1-  7  A7     ---    name    Description of name   ",
        "  9- 74  A66    ---    Unknown Description of Unknown",
        " 76-114  A39    ---    cart    Description of cart   ",
        "116-138  A23    ---    time    Description of time   ",
        "140-142  F3.1   m      q       Description of q      ",
        "--------------------------------------------------------------------------------",
        "Notes:",
        "--------------------------------------------------------------------------------",
        "HD81809 <SkyCoord (ICRS): (ra, dec) in deg",
        "    (330.564375, -61.65961111)> (0.41342785, -0.23329341, -0.88014294)  2019-01-01 00:00:00.000 1.0",
        "random  12                                                                 (0.41342785, -0.23329341, -0.88014294)  2019-01-01 00:00:00.000 1.0",
    ]
    t = Table()
    t["name"] = ["HD81809"]
    coord = SkyCoord(330.564375, -61.65961111, unit=u.deg)
    t["coord"] = Column(coord)
    t.add_row(["random", 12])
    t["cart"] = coord.cartesian
    t["time"] = Time("2019-1-1")
    t["q"] = u.Quantity(1.0, u.m)
    out = StringIO()
    t.write(out, format="ascii.mrt")
    lines = out.getvalue().splitlines()
    i_bbb = lines.index("=" * 80)
    lines = lines[i_bbb:]  # Select Byte-By-Byte section and later lines.
    # Check the written table.
    assert lines == exp_output


def test_write_extra_skycoord_cols():
    """
    Tests output for cases when table contains multiple ``SkyCoord`` columns.
    """
    exp_output = [
        "================================================================================",
        "Byte-by-byte Description of file: table.dat",
        "--------------------------------------------------------------------------------",
        " Bytes Format Units  Label     Explanations",
        "--------------------------------------------------------------------------------",
        " 1- 7  A7     ---    name    Description of name     ",
        " 9-10  I2     h      RAh     Right Ascension (hour)  ",
        "12-13  I2     min    RAm     Right Ascension (minute)",
        "15-27  F13.10 s      RAs     Right Ascension (second)",
        "   29  A1     ---    DE-     Sign of Declination     ",
        "30-31  I2     deg    DEd     Declination (degree)    ",
        "33-34  I2     arcmin DEm     Declination (arcmin)    ",
        "36-47  F12.9  arcsec DEs     Declination (arcsec)    ",
        "49-62  A14    ---    coord2  Description of coord2   ",
        "--------------------------------------------------------------------------------",
        "Notes:",
        "--------------------------------------------------------------------------------",
        "HD4760   0 49 39.9000000000 +06 24 07.999200000 12.4163 6.407 ",
        "HD81809 22 02 15.4500000000 -61 39 34.599996000 330.564 -61.66",
    ]
    t = Table()
    t["name"] = ["HD4760", "HD81809"]
    t["coord1"] = SkyCoord([12.41625, 330.564375], [6.402222, -61.65961111], unit=u.deg)
    t["coord2"] = SkyCoord([12.41630, 330.564400], [6.407, -61.66], unit=u.deg)
    out = StringIO()
    with pytest.warns(
        UserWarning,
        match=r"column 2 is being skipped with designation of a "
        r"string valued column `coord2`",
    ):
        t.write(out, format="ascii.mrt")

    lines = out.getvalue().splitlines()
    i_bbb = lines.index("=" * 80)
    lines = lines[i_bbb:]  # Select Byte-By-Byte section and following lines.
    # Check the written table.
    assert lines[:-2] == exp_output[:-2]

    for a, b in zip(lines[-2:], exp_output[-2:]):
        assert a[:18] == b[:18]
        assert a[30:42] == b[30:42]
        assert_allclose(np.fromstring(a[2:], sep=" "), np.fromstring(b[2:], sep=" "))


def test_write_skycoord_with_format():
    """
    Tests output with custom setting for ``SkyCoord`` (second) columns.
    """
    exp_output = [
        "================================================================================",
        "Byte-by-byte Description of file: table.dat",
        "--------------------------------------------------------------------------------",
        " Bytes Format Units  Label     Explanations",
        "--------------------------------------------------------------------------------",
        " 1- 7  A7     ---    name    Description of name     ",
        " 9-10  I2     h      RAh     Right Ascension (hour)  ",
        "12-13  I2     min    RAm     Right Ascension (minute)",
        "15-19  F5.2   s      RAs     Right Ascension (second)",
        "   21  A1     ---    DE-     Sign of Declination     ",
        "22-23  I2     deg    DEd     Declination (degree)    ",
        "25-26  I2     arcmin DEm     Declination (arcmin)    ",
        "28-31  F4.1   arcsec DEs     Declination (arcsec)    ",
        "--------------------------------------------------------------------------------",
        "Notes:",
        "--------------------------------------------------------------------------------",
        "HD4760   0 49 39.90 +06 24 08.0",
        "HD81809 22 02 15.45 -61 39 34.6",
    ]
    t = Table()
    t["name"] = ["HD4760", "HD81809"]
    t["coord"] = SkyCoord([12.41625, 330.564375], [6.402222, -61.65961111], unit=u.deg)

    out = StringIO()
    # This will raise a warning because `formats` is checked before the writer creating the
    # final list of columns is called.
    with pytest.warns(
        AstropyWarning,
        match=r"The key.s. {'[RD][AE]s', '[RD][AE]s'} specified in "
        r"the formats argument do not match a column name.",
    ):
        t.write(out, format="ascii.mrt", formats={"RAs": "05.2f", "DEs": "04.1f"})

    lines = out.getvalue().splitlines()
    i_bbb = lines.index("=" * 80)
    lines = lines[i_bbb:]  # Select Byte-By-Byte section and following lines.
    # Check the written table.
    assert lines == exp_output


def test_write_qtable():
    # Regression test for gh-12804
    qt = QTable([np.arange(4) * u.m, ["a", "b", "c", "ddd"]], names=["a", "b"])
    out = StringIO()
    qt.write(out, format="mrt")
    result = out.getvalue()
    assert "Description of a" in result
    assert "Description of b" in result


@pytest.mark.parametrize(
    "val", [float("nan"), np.nan, float("inf"), np.inf, float("-inf"), -np.inf]
)
def test_qtable_masked_invalid_quantity(val):
    # regression test for a bug where masks would be dropped
    # from QTable columns on export to MRT
    out = StringIO()
    data = [val, 0.0]
    mask = [True, False]

    t = QTable(data={"A": Masked(Quantity(data, "m"), mask=mask)})
    expected_out = [
        "   ",
        "0.0",
    ]
    t.write(out, format="ascii.mrt")
    assert out.getvalue().splitlines()[-2:] == expected_out

    # also try with the invalid value on the second index
    # because there's precedent for this case not behaving consistently
    # see https://github.com/astropy/astropy/issues/17840
    out_r = StringIO()
    t_r = QTable(data={"B": Masked(Quantity(data[::-1], "m"), mask=mask[::-1])})
    t_r.write(out_r, format="ascii.mrt")
    assert out_r.getvalue().splitlines()[-2:] == expected_out[::-1]


def test_masked_col_with_description():
    # regression test for a bug where the null flag would be prepended
    # to the user-specified description instead of inserting
    col = MaskedColumn(
        [1.5, 2.5],
        description="[0/10] desc",
        mask=[0, 1],
    )
    t = Table({"a": col})
    buffer = StringIO()
    t.write(buffer, format="ascii.mrt")
    lines = [L.rstrip() for L in buffer.getvalue().splitlines()]
    assert "1-3  F3.1   ---    a       [0.0/10.0] ? desc" in lines
