# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""Classes to read AAS MRT table format.

Ref: https://journals.aas.org/mrt-standards

:Copyright: Smithsonian Astrophysical Observatory (2021)
:Author: Tom Aldcroft (aldcroft@head.cfa.harvard.edu), \
         Suyog Garg (suyog7130@gmail.com)
"""

import re
import warnings
from dataclasses import dataclass, replace
from enum import Enum, auto
from io import StringIO
from string import Template
from textwrap import wrap
from typing import Literal, Protocol, Self, assert_never, cast, final

import numpy as np

from astropy import units as u
from astropy.table import Column, MaskedColumn, Table
from astropy.utils.exceptions import AstropyDeprecationWarning
from astropy.utils.masked import Masked

from . import cds, core, fixedwidth

MAX_SIZE_README_LINE = 80


__doctest_skip__ = ["*"]


BYTE_BY_BYTE_TEMPLATE = [
    "Byte-by-byte Description of file: $file",
    "--------------------------------------------------------------------------------",
    " Bytes Format Units  Label     Explanations",
    "--------------------------------------------------------------------------------",
    "$bytebybyte",
    "--------------------------------------------------------------------------------",
]

MRT_TEMPLATE = [
    "Title:",
    "Authors:",
    "Table:",
    "================================================================================",
    "$bytebybyte",
    "Notes:",
    "--------------------------------------------------------------------------------",
]


type _SquareBracket = Literal["[", "]"]
type _OrderFlag = Literal["+", "+=", "-", "-="]


class _ColumnType(Enum):
    INTEGER = auto()
    FLOAT = auto()
    STRING = auto()


class _Exportable(Protocol):
    def export(self) -> str: ...


@final
@dataclass(kw_only=True, frozen=True, slots=True)
class _Blank:
    def export(self) -> Literal[""]:
        return ""


@final
@dataclass(kw_only=True, frozen=True, slots=True)
class _NumericalRange[N: (int, float)]:
    opener: _SquareBracket
    closer: _SquareBracket
    lo: N | None = None
    hi: N | None = None

    def export(self) -> str:
        match self.lo, self.hi:
            case None, None:
                sep = ""
            case _:
                sep = "/"
        return (
            f"{self.opener}"
            f"{self.lo if self.lo is not None else ''}"
            f"{sep}"
            f"{self.hi if self.hi is not None else ''}"
            f"{self.closer}"
        )


@final
@dataclass(kw_only=True, frozen=True, slots=True)
class _CharacterSet:
    allowlist: set[str]

    def export(self) -> str:
        return f"[{''.join(sorted(self.allowlist))}]"


_ANY_LIMITS_PATTERN = (
    r"(?P<opener>\[|\])"
    r"(?P<content>.*)"
    r"(?P<closer>\[|\])"
)
_ANY_LIMITS_REGEXP = re.compile(_ANY_LIMITS_PATTERN)


@final
@dataclass(kw_only=True, frozen=True, slots=True)
class _Limits:
    opener: _SquareBracket
    closer: _SquareBracket
    content: str

    @classmethod
    def from_str(cls, expr: str, /) -> Self:
        if (m := _ANY_LIMITS_REGEXP.fullmatch(expr)) is None:
            raise ValueError(f"invalid limits expression {expr!r}")

        return cls(
            opener=cast(_SquareBracket, m.group("opener")),
            closer=cast(_SquareBracket, m.group("closer")),
            content=m.group("content"),
        )

    def as_numerical_range[N: (int, float)](
        self, tp: type[N], /
    ) -> "_NumericalRange[N]":
        if not self.content:
            return _NumericalRange(
                opener=self.opener, closer=self.closer, lo=None, hi=None
            )

        sep_candidates: list[str] = re.findall(r"/|,", self.content)
        if len(sep_candidates) != 1:
            raise ValueError(
                f"Failed to parse {self.content!r} as a numerical range "
                "(could not determine separator used)"
            )
        sep = sep_candidates[0]
        lo_str, _, hi_str = self.content.partition(sep)

        exceptions: list[Exception] = []

        lo: N | None
        if lo_str:
            try:
                lo = tp(lo_str)
            except Exception as exc:
                exceptions.append(exc)
        else:
            lo = None

        hi: N | None
        if hi_str:
            try:
                hi = tp(hi_str)
            except Exception as exc:
                exceptions.append(exc)
        else:
            hi = None

        if len(exceptions) > 1:
            raise ExceptionGroup(
                "multiple issues while converting limits to numerical range", exceptions
            )
        elif exceptions:
            raise exceptions[0]

        return _NumericalRange(opener=self.opener, closer=self.closer, lo=lo, hi=hi)

    def as_character_set(self) -> _CharacterSet:
        exceptions: list[Exception] = []
        if self.opener != "[":
            exceptions.append(
                ValueError(
                    f"opener {self.opener!r} is not allowed for a character set (expected '[')"
                )
            )

        if self.closer != "]":
            exceptions.append(
                ValueError(
                    f"closer {self.closer!r} is not allowed for a character set (expected ']')"
                )
            )

        if not self.content:
            exceptions.append(ValueError("a character set cannot be empty"))

        if len(exceptions) > 1:
            raise ExceptionGroup(
                "multiple issues while converting limits to character set", exceptions
            )
        elif exceptions:
            raise exceptions[0]

        # any duplicate is silently dropped here
        return _CharacterSet(allowlist=set(self.content))


_ANY_NULL_EXPR_PATTERN = (
    r"(?P<null_flag>[\?!])"
    # if the null flag is '?' we can match what follows as a null value
    r"("
    r"(?<=\?)="  # positive lookbehind
    r"("
    # there are 2 ways to represent a null value. Try to match either, from
    # stricter to looser.
    # 1. with quotes, whitespace characters are allowed, but the quote
    # character itself isn't
    r"(?P<null_quote>[\"'])(?P<null_value_quoted>[^(?P=null_quote)]+)(?P=null_quote)"
    r"|"
    # 2. without quotes, a null value is trivially terminated by any whitespace
    # TODO: refine this pattern so an order flag also terminates the value ?
    r"(?P<null_value_bare>\S+)"
    r")"
    r")?"
)
_ANY_NULL_EXPR_REGEXP = re.compile(_ANY_NULL_EXPR_PATTERN)


@final
@dataclass(kw_only=True, frozen=True, slots=True)
class _NullExpression:
    flag: Literal["?", "!"] | None = None
    value: str | None = None

    def __post_init__(self) -> None:
        exceptions: list[Exception] = []
        if self.flag not in {"?", "!", None}:
            exceptions.append(
                ValueError(
                    f"invalid null flag {self.flag!r} "
                    "(expected one of {'?', '!', None})"
                )
            )
        if self.flag != "?" and self.value is not None:
            exceptions.append(
                ValueError(
                    f"did not except null value {self.value!r} "
                    f"following null flag {self.flag!r}"
                )
            )

        if len(exceptions) > 1:
            raise ExceptionGroup("multiple issues with null expression", exceptions)
        elif exceptions:
            raise exceptions[0]

    @classmethod
    def from_str(cls, expr: str, /) -> Self:
        if (m := _ANY_NULL_EXPR_REGEXP.fullmatch(expr)) is None:
            raise ValueError(f"invalid null expression {expr!r}")

        value: str | None = m.group("null_value_quoted") or m.group("null_value_bare")

        match flag := m.group("null_flag"):
            case None:
                return cls()
            case "?":
                return cls(flag=flag, value=value)
            case "!":
                assert value is None  # redundant sanity check
                return cls(flag=flag)
            case _:  # pragma: no coverage
                raise AssertionError(
                    "Failed to parse null flag. Please report this as a bug."
                )

    def export(self) -> str:
        return f"{self.flag or ''}{f'={self.value}' if self.value is not None else ''}"


_EXPLANATIONS_REGEXP = re.compile(
    r"\s*"
    rf"(?P<limits>{_ANY_LIMITS_PATTERN})?"
    r"\s*"
    rf"(?P<null_expr>{_ANY_NULL_EXPR_PATTERN})?"
    r"\s*"
    r"(?P<order_flag>[+-]=?)?"
    r"\s*"
    r"(?P<body>(?s:.+))?",
)

_MARKUP_REGEXPS = frozenset(
    {
        _ANY_LIMITS_REGEXP,
        _ANY_NULL_EXPR_REGEXP,
    }
)


@staticmethod
def _normalize_whitespace(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


@final
@dataclass(kw_only=True, frozen=True, slots=True)
class _Explanation:
    limits: _Limits | None = None
    null: _NullExpression | None = None
    order_flag: _OrderFlag | None = None
    body: str | None = None

    def __post_init__(self) -> None:
        # init-level normalization
        original_body = self.body
        if self.body is not None:
            # normalize whitespace and newlines
            object.__setattr__(self, "body", _normalize_whitespace(self.body) or None)

        # (in)validation
        warnings_: list[tuple[str, type[Warning]]] = []
        exceptions: list[Exception] = []
        if self.order_flag not in {"+", "+=", "-", "-=", None}:
            exceptions.append(
                ValueError(
                    f"invalid order flag {self.order_flag!r} "
                    "(expected one of {'+', '+=', '-', '-=', None})"
                )
            )

        elif self.order_flag is not None and self.limits is None:
            exceptions.append(
                ValueError(
                    f"setting an order flag (found {self.order_flag!r}) "
                    "is not allowed without a limit block."
                )
            )

        if self.body is None:
            w = (
                (
                    "Explanation body is missing "
                    "(could be empty or pure whitespace). "
                    "This is deprecated since astropy 9.0.0 and "
                    "will be rejected in a future version."
                ),
                AstropyDeprecationWarning,
            )
            warnings_.append(w)

        elif (not self.null and self.limits is None and self.order_flag is None) and (
            any(regexp.match(self.body) for regexp in _MARKUP_REGEXPS)
        ):
            w = (
                (
                    "Explanation object doesn't appear stable to export/import "
                    "roundtrips. This may indicate misuse of special characters. "
                    "This will be a hard error in a future version.\n"
                    "If you believe this warning to be spurious, "
                    "please report this as a bug to astropy developers."
                ),
                AstropyDeprecationWarning,
            )
            warnings_.append(w)

        for msg, category in warnings_:
            # stacklevel=1 is the only somewhat useful value possible within
            # this method, because __init__ is generated and cannot be
            # included in tracebacks
            warnings.warn(msg, category, stacklevel=1)

        if len(exceptions) > 1:
            raise ExceptionGroup("multiple issues with explanation fields", exceptions)
        elif exceptions:
            raise exceptions[0]

    @classmethod
    def from_str(cls, s: str, /) -> Self:
        if (match := _EXPLANATIONS_REGEXP.match(s)) is None:  # pragma: no coverage
            # the 'body' group is supposed to accept any valid *single-line* str
            # thus, we don't *expect* this branch to be reachable,
            # though it is useful in debugging and static analysis
            raise ValueError(
                f"Failed to match {s!r} against explanation regexp. "
                "Please report this as a bug."
            )

        match match.group("limits"):
            case None:
                limits = None
            case str(expr):
                limits = _Limits.from_str(expr)
            case _ as unreachable:  # pragma: no cover
                # at the time of writing, typeshed's annotations for Match.group
                # are insufficiently precise for type checkers to confirm this
                # branch as unreachable at static analysis time, but it really is
                assert_never(unreachable)  # ty: ignore

        match match.group("null_expr"):
            case None:
                null = None
            case str(expr):
                null = _NullExpression.from_str(expr)
            case _ as unreachable:  # pragma: no cover
                assert_never(unreachable)  # ty: ignore

        return cls(
            body=match.group("body"),
            limits=limits,
            order_flag=cast(_OrderFlag, match.group("order_flag")),
            null=null,
        )

    def constrained_to(self, tp: _ColumnType, /) -> _Exportable:
        limits: _Exportable
        if self.limits is None:
            limits = _Blank()
        else:
            L = self.limits
            match tp:
                case _ColumnType.INTEGER:
                    limits = L.as_numerical_range(int)
                case _ColumnType.FLOAT:
                    limits = L.as_numerical_range(float)
                case _ColumnType.STRING:
                    limits = L.as_character_set()
                case _ as unreachable:
                    assert_never(unreachable)

        return _TypedExplanation(
            limits=limits,
            null=self.null or _Blank(),
            order_flag=self.order_flag,
            body=self.body,
        )


@final
@dataclass(kw_only=True, frozen=True, slots=True)
class _TypedExplanation:
    limits: _Exportable = _Blank()
    null: _Exportable = _Blank()
    order_flag: _OrderFlag | None = None
    body: str | None = None

    def export(self) -> str:
        elements = [
            f"{self.limits.export()}",
            f"{self.null.export()}",
            f"{self.order_flag or ''}",
            f"{self.body or ''}",
        ]
        # TODO: only add a space before body
        # this isn't hard to do *here*, but requires fine tuning in parsing
        return _normalize_whitespace(" ".join(elements))


class MrtSplitter(fixedwidth.FixedWidthSplitter):
    """
    Contains the join function to left align the MRT columns
    when writing to a file.
    """

    def join(self, vals, widths):
        vals = [val + " " * (width - len(val)) for val, width in zip(vals, widths)]
        return self.delimiter.join(vals)


class MrtHeader(cds.CdsHeader):
    _subfmt = "MRT"

    def _split_float_format(self, value):
        """
        Splits a Float string into different parts to find number
        of digits after decimal and check if the value is in Scientific
        notation.

        Parameters
        ----------
        value : str
            String containing the float value to split.

        Returns
        -------
        fmt: (int, int, int, bool, bool)
            List of values describing the Float string.
            (size, dec, ent, sign, exp)
            size, length of the given string.
            ent, number of digits before decimal point.
            dec, number of digits after decimal point.
            sign, whether or not given value signed.
            exp, is value in Scientific notation?
        """
        regfloat = re.compile(
            r"""(?P<sign> [+-]*)
                (?P<ent> [^eE.]+)
                (?P<deciPt> [.]*)
                (?P<decimals> [0-9]*)
                (?P<exp> [eE]*-*)[0-9]*""",
            re.VERBOSE,
        )
        mo = regfloat.match(value)

        if mo is None:
            raise Exception(f"{value} is not a float number")
        return (
            len(value),
            len(mo.group("ent")),
            len(mo.group("decimals")),
            mo.group("sign") != "",
            mo.group("exp") != "",
        )

    def _set_column_val_limits(self, col):
        """
        Sets the ``col.min`` and ``col.max`` column attributes,
        taking into account columns with Null values.
        """
        col.max = max(col)
        col.min = min(col)
        if col.max is np.ma.core.MaskedConstant:
            col.max = None
        if col.min is np.ma.core.MaskedConstant:
            col.min = None

    def column_float_formatter(self, col):
        """
        String formatter function for a column containing Float values.
        Checks if the values in the given column are in Scientific notation,
        by splitting the value string. It is assumed that the column either has
        float values or Scientific notation.

        A ``col.formatted_width`` attribute is added to the column. It is not added
        if such an attribute is already present, say when the ``formats`` argument
        is passed to the writer. A properly formatted format string is also added as
        the ``col.format`` attribute.

        Parameters
        ----------
        col : A ``Table.Column`` object.
        """
        # maxsize: maximum length of string containing the float value.
        # maxent: maximum number of digits places before decimal point.
        # maxdec: maximum number of digits places after decimal point.
        # maxprec: maximum precision of the column values, sum of maxent and maxdec.
        maxsize, maxprec, maxent, maxdec = 1, 0, 1, 0
        sign = False
        fformat = "F"

        # Find maximum sized value in the col
        for val in col.str_vals:
            # Skip null values
            if val is None or val == "":
                continue

            # Find format of the Float string
            fmt = self._split_float_format(val)
            # If value is in Scientific notation
            if fmt[4] is True:
                # if the previous column value was in normal Float format
                # set maxsize, maxprec and maxdec to default.
                if fformat == "F":
                    maxsize, maxprec, maxdec = 1, 0, 0
                # Designate the column to be in Scientific notation.
                fformat = "E"
            else:
                # Move to next column value if
                # current value is not in Scientific notation
                # but the column is designated as such because
                # one of the previous values was.
                if fformat == "E":
                    continue

            maxsize = max(maxsize, fmt[0])
            maxent = max(maxent, fmt[1])
            maxdec = max(maxdec, fmt[2])
            if fmt[3]:
                sign = True

            maxprec = max(maxprec, fmt[1] + fmt[2])

        if fformat == "E":
            # If ``formats`` not passed.
            if getattr(col, "formatted_width", None) is None:
                col.formatted_width = maxsize
                if sign:
                    col.formatted_width += 1
            # Number of digits after decimal is replaced by the precision
            # for values in Scientific notation, when writing that Format.
            col.fortran_format = fformat + str(col.formatted_width) + "." + str(maxprec)
            col.format = str(col.formatted_width) + "." + str(maxdec) + "e"
        else:
            lead = ""
            if (
                getattr(col, "formatted_width", None) is None
            ):  # If ``formats`` not passed.
                col.formatted_width = maxent + maxdec + 1
                if sign:
                    col.formatted_width += 1
            elif col.format.startswith("0"):
                # Keep leading zero, if already set in format - primarily for `seconds` columns
                # in coordinates; may need extra case if this is to be also supported with `sign`.
                lead = "0"
            col.fortran_format = fformat + str(col.formatted_width) + "." + str(maxdec)
            col.format = lead + col.fortran_format[1:] + "f"

    def write_byte_by_byte(self):
        """
        Writes the Byte-By-Byte description of the table.

        Columns that are `astropy.coordinates.SkyCoord` or `astropy.time.TimeSeries`
        objects or columns with values that are such objects are recognized as such,
        and some predefined labels and description is used for them.
        See the Vizier MRT Standard documentation in the link below for more details
        on these. An example Byte-By-Byte table is shown here.

        See: https://vizier.unistra.fr/doc/catstd-3.1.htx

        Example::

        --------------------------------------------------------------------------------
        Byte-by-byte Description of file: table.dat
        --------------------------------------------------------------------------------
        Bytes Format Units  Label     Explanations
        --------------------------------------------------------------------------------
         1- 8  A8     ---    names   Description of names
        10-14  E5.1   ---    e       [-3160000.0/0.01] Description of e
        16-23  F8.5   ---    d       [22.25/27.25] Description of d
        25-31  E7.1   ---    s       [-9e+34/2.0] Description of s
        33-35  I3     ---    i       [-30/67] Description of i
        37-39  F3.1   ---    sameF   [5.0/5.0] Description of sameF
        41-42  I2     ---    sameI   [20] Description of sameI
        44-45  I2     h      RAh     Right Ascension (hour)
        47-48  I2     min    RAm     Right Ascension (minute)
        50-67  F18.15 s      RAs     Right Ascension (second)
           69  A1     ---    DE-     Sign of Declination
        70-71  I2     deg    DEd     Declination (degree)
        73-74  I2     arcmin DEm     Declination (arcmin)
        76-91  F16.13 arcsec DEs     Declination (arcsec)

        --------------------------------------------------------------------------------
        """
        # Get column widths
        vals_list = list(zip(*self.data.str_vals()))

        for i, col in enumerate(self.cols):
            col.width = max(len(vals[i]) for vals in vals_list)
            if self.start_line is not None:
                col.width = max(col.width, len(col.info.name))
        widths = [col.width for col in self.cols]

        startb = 1  # Byte count starts at 1.

        # Set default width of the Bytes count column of the Byte-By-Byte table.
        # This ``byte_count_width`` value helps align byte counts with respect
        # to the hyphen using a format string.
        byte_count_width = len(str(sum(widths) + len(self.cols) - 1))

        # Format string for Start Byte and End Byte
        singlebfmt = "{:" + str(byte_count_width) + "d}"
        fmtb = singlebfmt + "-" + singlebfmt
        # Add trailing single whitespaces to Bytes column for better visibility.
        singlebfmt += " "
        fmtb += " "

        # Set default width of Label and Description Byte-By-Byte columns.
        max_label_width, max_descrip_size = 7, 16

        bbb = Table(
            names=["Bytes", "Format", "Units", "Label", "Explanations"], dtype=[str] * 5
        )

        # Invalidate non MRT-compliant values early
        have_nonfinite: list[str] = []
        for col in self.cols:
            # Check if column is MaskedColumn
            if isinstance(col, MaskedColumn):
                col.has_null = True
                col_data = col.data.data[~col.mask]
            else:
                col.has_null = False
                col_data = col.data

            if col.dtype.kind in "fc" and not np.all(np.isfinite(col_data)):
                have_nonfinite.append(col.name)

        if have_nonfinite:
            raise ValueError(
                "The following columns contain NaNs or infs, "
                f"which are not allowed in MRT: {', '.join(have_nonfinite)}\n"
                "Mask these values to write them as null (blank) entries."
            )

        # Iterate over the columns to write Byte-By-Byte rows.
        for i, col in enumerate(self.cols):
            if col.format is not None:
                col.formatted_width = max(len(sval) for sval in col.str_vals)

            # Set MRTColumn type, size and format.
            tp: _ColumnType
            if np.issubdtype(col.dtype, np.integer):
                tp = _ColumnType.INTEGER
                # Integer formatter
                self._set_column_val_limits(col)
                # If ``formats`` not passed.
                if getattr(col, "formatted_width", None) is None:
                    col.formatted_width = max(len(str(col.max)), len(str(col.min)))
                col.fortran_format = "I" + str(col.formatted_width)
                if col.format is None:
                    col.format = ">" + col.fortran_format[1:]

            elif np.issubdtype(col.dtype, np.dtype(float).type):
                tp = _ColumnType.FLOAT
                # Float formatter
                self._set_column_val_limits(col)
                self.column_float_formatter(col)

            else:
                # String formatter, ``np.issubdtype(col.dtype, str)`` is ``True``.
                tp = _ColumnType.STRING
                dtype = col.dtype.str
                if col.has_null:
                    mcol = col
                    mcol.fill_value = ""
                    coltmp = Column(mcol.filled(), dtype=str)
                    dtype = coltmp.dtype.str
                # If ``formats`` not passed.
                if getattr(col, "formatted_width", None) is None:
                    col.formatted_width = int(re.search(r"(\d+)$", dtype).group(1))
                col.fortran_format = "A" + str(col.formatted_width)
                col.format = str(col.formatted_width) + "s"

            endb = col.formatted_width + startb - 1

            # ``mixin`` columns converted to string valued columns will not have a name
            # attribute. In those cases, a ``Unknown`` column label is put, indicating that
            # such columns can be better formatted with some manipulation before calling
            # the MRT writer.
            if col.name is None:
                col.name = "Unknown"

            # Set column description.
            if col.description is not None:
                description = _Explanation.from_str(col.description)
            else:
                description = _Explanation(body=f"Description of {col.name}")

            # Set null flag in column description
            if col.has_null:
                null = description.null or _NullExpression()

                match null.flag:
                    case "?":
                        pass
                    case "!":
                        raise RuntimeError  # placeholder exception
                    case None:
                        description = replace(description, null=replace(null, flag="?"))
                    case _ as unreachable:
                        assert_never(unreachable)

            normalized_description = description.constrained_to(tp).export()

            # Set column unit
            if col.unit is not None:
                col_unit = col.unit.to_string("cds")
            elif col.name.lower().find("magnitude") > -1:
                # ``col.unit`` can still be ``None``, if the unit of column values
                # is ``Magnitude``, because ``astropy.units.Magnitude`` is actually a class.
                # Unlike other units which are instances of ``astropy.units.Unit``,
                # application of the ``Magnitude`` unit calculates the logarithm
                # of the values. Thus, the only way to check for if the column values
                # have ``Magnitude`` unit is to check the column name.
                col_unit = "mag"
            else:
                col_unit = "---"

            # Find the maximum label and description column widths.
            max_label_width = max(len(col.name), max_label_width)
            max_descrip_size = max(len(normalized_description), max_descrip_size)

            # Add a row for the Sign of Declination in the bbb table
            if col.name == "DEd":
                bbb.add_row(
                    [
                        singlebfmt.format(startb),
                        "A1",
                        "---",
                        "DE-",
                        "Sign of Declination",
                    ]
                )
                col.fortran_format = "I2"
                startb += 1

            # Add Byte-By-Byte row to bbb table
            bbb.add_row(
                [
                    singlebfmt.format(startb)
                    if startb == endb
                    else fmtb.format(startb, endb),
                    col.fortran_format or "",
                    col_unit,
                    col.name or "",
                    normalized_description,
                ]
            )
            startb = endb + 2

        # Properly format bbb columns
        bbblines = StringIO()
        bbb.write(
            bbblines,
            format="ascii.fixed_width_no_header",
            delimiter=" ",
            bookend=False,
            delimiter_pad=None,
            formats={
                "Format": "<6s",
                "Units": "<6s",
                "Label": "<" + str(max_label_width) + "s",
                "Explanations": "" + str(max_descrip_size) + "s",
            },
        )

        # Get formatted bbb lines
        bbblines = bbblines.getvalue().splitlines()

        # ``nsplit`` is the number of whitespaces to prefix to long description
        # lines in order to wrap them. It is the sum of the widths of the
        # previous 4 columns plus the number of single spacing between them.
        # The hyphen in the Bytes column is also counted.
        nsplit = byte_count_width * 2 + 1 + 12 + max_label_width + 4

        # Wrap line if it is too long
        buff = ""
        for newline in bbblines:
            if len(newline) > MAX_SIZE_README_LINE:
                buff += ("\n").join(
                    wrap(
                        newline,
                        subsequent_indent=" " * nsplit,
                        width=MAX_SIZE_README_LINE,
                    )
                )
                buff += "\n"
            else:
                buff += newline + "\n"

        # Last value of ``endb`` is the sum of column widths after formatting.
        self.linewidth = endb

        # Remove the last extra newline character from Byte-By-Byte.
        return buff[:-1]

    def write(self, lines):
        """
        Writes the Header of the MRT table, aka ReadMe, which
        also contains the Byte-By-Byte description of the table.
        """
        from astropy.coordinates import SkyCoord

        # Recognised ``SkyCoord.name`` forms with their default column names (helio* require SunPy).
        coord_systems = {
            "galactic": ("GLAT", "GLON", "b", "l"),
            "ecliptic": ("ELAT", "ELON", "lat", "lon"),  # 'geocentric*ecliptic'
            "heliographic": ("HLAT", "HLON", "lat", "lon"),  # '_carrington|stonyhurst'
            "helioprojective": ("HPLT", "HPLN", "Ty", "Tx"),
        }
        eqtnames = ["RAh", "RAm", "RAs", "DEd", "DEm", "DEs"]

        # list to store indices of columns that are modified.
        to_pop = []

        # For columns that are instances of ``SkyCoord`` and other ``mixin`` columns
        # or whose values are objects of these classes.
        for i, col in enumerate(self.cols):
            # If col is a ``Column`` object but its values are ``SkyCoord`` objects,
            # convert the whole column to ``SkyCoord`` object, which helps in applying
            # SkyCoord methods directly.
            if not isinstance(col, SkyCoord) and isinstance(col[0], SkyCoord):
                try:
                    col = SkyCoord(col)
                except (ValueError, TypeError):
                    # If only the first value of the column is a ``SkyCoord`` object,
                    # the column cannot be converted to a ``SkyCoord`` object.
                    # These columns are converted to ``Column`` object and then converted
                    # to string valued column.
                    if not isinstance(col, Column):
                        col = Column(col)
                    col = Column([str(val) for val in col])
                    self.cols[i] = col
                    continue

            # Replace single ``SkyCoord`` column by its coordinate components if no coordinate
            # columns of the corresponding type exist yet.
            if isinstance(col, SkyCoord):
                # If coordinates are given in RA/DEC, divide each them into hour/deg,
                # minute/arcminute, second/arcsecond columns.
                if (
                    "ra" in col.representation_component_names.keys()
                    and len(set(eqtnames) - set(self.colnames)) == 6
                ):
                    ra_c, dec_c = col.ra.hms, col.dec.dms
                    coords = [
                        ra_c.h.round().astype("i1"),
                        ra_c.m.round().astype("i1"),
                        ra_c.s,
                        dec_c.d.round().astype("i1"),
                        dec_c.m.round().astype("i1"),
                        dec_c.s,
                    ]
                    coord_units = [u.h, u.min, u.second, u.deg, u.arcmin, u.arcsec]
                    coord_descrip = [
                        "Right Ascension (hour)",
                        "Right Ascension (minute)",
                        "Right Ascension (second)",
                        "Declination (degree)",
                        "Declination (arcmin)",
                        "Declination (arcsec)",
                    ]
                    for coord, name, coord_unit, descrip in zip(
                        coords, eqtnames, coord_units, coord_descrip
                    ):
                        # Have Sign of Declination only in the DEd column.
                        if name in ["DEm", "DEs"]:
                            coord_col = Column(
                                list(np.abs(coord)),
                                name=name,
                                unit=coord_unit,
                                description=descrip,
                            )
                        else:
                            coord_col = Column(
                                list(coord),
                                name=name,
                                unit=coord_unit,
                                description=descrip,
                            )
                        # Set default number of digits after decimal point for the
                        # second values, and deg-min to (signed) 2-digit zero-padded integer.
                        if name == "RAs":
                            coord_col.format = "013.10f"
                        elif name == "DEs":
                            coord_col.format = "012.9f"
                        elif name == "RAh":
                            coord_col.format = "2d"
                        elif name == "DEd":
                            coord_col.format = "+03d"
                        elif name.startswith(("RA", "DE")):
                            coord_col.format = "02d"
                        self.cols.append(coord_col)
                    to_pop.append(i)  # Delete original ``SkyCoord`` column.

                # For all other coordinate types, simply divide into two columns
                # for latitude and longitude resp. with the unit used been as it is.

                else:
                    frminfo = ""
                    for frame, latlon in coord_systems.items():
                        if (
                            frame in col.name
                            and len(set(latlon[:2]) - set(self.colnames)) == 2
                        ):
                            if frame != col.name:
                                frminfo = f" ({col.name})"
                            lon_col = Column(
                                getattr(col, latlon[3]),
                                name=latlon[1],
                                description=f"{frame.capitalize()} Longitude{frminfo}",
                                unit=col.representation_component_units[latlon[3]],
                                format=".12f",
                            )
                            lat_col = Column(
                                getattr(col, latlon[2]),
                                name=latlon[0],
                                description=f"{frame.capitalize()} Latitude{frminfo}",
                                unit=col.representation_component_units[latlon[2]],
                                format="+.12f",
                            )
                            self.cols.append(lon_col)
                            self.cols.append(lat_col)
                            to_pop.append(i)  # Delete original ``SkyCoord`` column.

                # Convert all other ``SkyCoord`` columns that are not in the above three
                # representations to string valued columns. Those could either be types not
                # supported yet (e.g. 'helioprojective'), or already present and converted.
                # If there were any extra ``SkyCoord`` columns of one kind after the first one,
                # then their decomposition into their component columns has been skipped.
                # This is done in order to not create duplicate component columns.
                # Explicit renaming of the extra coordinate component columns by appending some
                # suffix to their name, so as to distinguish them, is not yet implemented.
                if i not in to_pop:
                    warnings.warn(
                        f"Coordinate system of type '{col.name}' already stored in"
                        " table as CDS/MRT-syle columns or of unrecognized type. So"
                        f" column {i} is being skipped with designation of a string"
                        f" valued column `{self.colnames[i]}`.",
                        UserWarning,
                    )
                    self.cols.append(Column(col.to_string(), name=self.colnames[i]))
                    to_pop.append(i)  # Delete original ``SkyCoord`` column.

            # Convert all other ``mixin`` columns to ``Column`` objects.
            # Parsing these may still lead to errors!
            elif not isinstance(c := col, Column):
                col = Column(c, name=self.colnames[i])
                # If column values are ``object`` types, convert them to string.
                if np.issubdtype(col.dtype, np.dtype(object).type):
                    col = Column([str(val) for val in col], name=col.name)
                if isinstance(c, Masked):
                    col = Masked(col, mask=c.mask)
                self.cols[i] = col

        # Delete original ``SkyCoord`` columns, if there were any.
        for i in to_pop[::-1]:
            self.cols.pop(i)

        # Check for any left over extra coordinate columns.
        if any(x in self.colnames for x in ["RAh", "DEd", "ELON", "GLAT"]):
            # At this point any extra ``SkyCoord`` columns should have been converted to string
            # valued columns, together with issuance of a warning, by the coordinate parser above.
            # This test is just left here as a safeguard.
            for i, col in enumerate(self.cols):
                if isinstance(col, SkyCoord):
                    self.cols[i] = Column(col.to_string(), name=self.colnames[i])
                    message = (
                        "Table already has coordinate system in CDS/MRT-syle columns. "
                        f"So column {i} should have been replaced already with "
                        f"a string valued column `{self.colnames[i]}`."
                    )
                    raise core.InconsistentTableError(message)

        # Get Byte-By-Byte description and fill the template
        bbb_template = Template("\n".join(BYTE_BY_BYTE_TEMPLATE))
        byte_by_byte = bbb_template.substitute(
            {"file": "table.dat", "bytebybyte": self.write_byte_by_byte()}
        )

        # Fill up the full ReadMe
        rm_template = Template("\n".join(MRT_TEMPLATE))
        readme_filled = rm_template.substitute({"bytebybyte": byte_by_byte})
        lines.append(readme_filled)


class MrtData(cds.CdsData):
    """MRT table data reader."""

    _subfmt = "MRT"
    splitter_class = MrtSplitter

    def write(self, lines):
        self.splitter.delimiter = " "
        fixedwidth.FixedWidthData.write(self, lines)


class Mrt(core.BaseReader):
    """AAS MRT (Machine-Readable Table) format table.

    **Reading**
    ::

      >>> from astropy.io import ascii
      >>> table = ascii.read('data.mrt', format='mrt')

    **Writing**

    Use ``ascii.write(table, 'data.mrt', format='mrt')`` to  write tables to
    Machine Readable Table (MRT) format.

    Note that the metadata of the table, apart from units, column names and
    description, will not be written. These have to be filled in by hand later.

    See also: :ref:`cds_mrt_format`.

    Caveats:

    * The Units and Explanations are available in the column ``unit`` and
      ``description`` attributes, respectively.
    * The other metadata defined by this format is not available in the output table.
    """

    _format_name = "mrt"
    _io_registry_format_aliases = ["mrt"]
    _io_registry_can_write = True
    _description = "MRT format table"

    data_class = MrtData
    header_class = MrtHeader

    def write(self, table=None):
        # Construct for writing empty table is not yet done.
        if len(table) == 0:
            raise NotImplementedError

        self.data.header = self.header
        self.header.position_line = None
        self.header.start_line = None

        # Create a copy of the ``table``, so that it the copy gets modified and
        # written to the file, while the original table remains as it is.
        table = table.copy()
        return super().write(table)
