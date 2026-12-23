# Licensed under a 3-clause BSD style license - see LICENSE.rst

"""
This module tests some of the methods related to YAML serialization.
"""

from io import StringIO

import numpy as np
import pytest
from yaml import SafeDumper

import astropy.coordinates as coords
import astropy.units as u
from astropy.coordinates import (
    Angle,
    CartesianDifferential,
    CartesianRepresentation,
    EarthLocation,
    Latitude,
    Longitude,
    SkyCoord,
    SphericalCosLatDifferential,
    SphericalDifferential,
    SphericalRepresentation,
    UnitSphericalRepresentation,
    frame_transform_graph,
)
from astropy.coordinates.tests.test_representation import representation_equal
from astropy.io.ascii import InconsistentTableError
from astropy.io.misc.yaml import AstropyDumper, dump, load, load_all
from astropy.table import QTable, SerializedColumn, Table
from astropy.time import Time


@pytest.mark.parametrize(
    "c",
    [
        True,
        np.uint8(8),
        np.int16(4),
        np.int32(1),
        np.int64(3),
        np.int64(2**63 - 1),
        2.0,
        np.float64(),
        3 + 4j,
        np.complex64(3 + 4j),
        np.complex128(1.0 - 2**-52 + 1j * (1.0 - 2**-52)),
    ],
)
def test_numpy_types(c):
    cy = load(dump(c))
    assert c == cy


@pytest.mark.parametrize("c", [float("inf"), float("-inf"), np.inf, -np.inf])
def test_astropydumper_represent_float_override(c):
    # AstropyDumper overrides SafeDumper.represent_float, which has multiple
    # branches, not all of which are intended to deviate.
    # Check that the subclass behave as its parent in these cases.
    d1 = SafeDumper(stream=StringIO())
    d2 = AstropyDumper(stream=StringIO())
    assert d2.represent_float(c).value == d1.represent_float(c).value


@pytest.mark.parametrize(
    "c", [u.m, u.m / u.s, u.hPa, u.dimensionless_unscaled, u.Unit("m, (cm, um)")]
)
def test_unit(c):
    cy = load(dump(c))
    if isinstance(c, (u.CompositeUnit, u.StructuredUnit)):
        assert c == cy
    else:
        assert c is cy


@pytest.mark.parametrize("c", [u.Unit("bakers_dozen", 13 * u.one), u.def_unit("magic")])
def test_custom_unit(c):
    s = dump(c)
    with pytest.warns(u.UnitsWarning, match=f"'{c!s}' did not parse") as w:
        cy = load(s)
    assert len(w) == 1
    assert isinstance(cy, u.UnrecognizedUnit)
    assert str(cy) == str(c)

    with u.add_enabled_units(c):
        cy2 = load(s)
        assert cy2 is c


@pytest.mark.parametrize(
    "c",
    [
        Angle("1 2 3", unit="deg"),
        Longitude("1 2 3", unit="deg"),
        Latitude("1 2 3", unit="deg"),
        [[1], [3]] * u.m,
        np.array([[1, 2], [3, 4]], order="F"),
        np.array([[1, 2], [3, 4]], order="C"),
        np.array([1, 2, 3, 4])[::2],
        np.array([(1.0, 2), (3.0, 4)], dtype="f8,i4"),  # array with structured dtype.
        np.array((1.0, 2), dtype="f8,i4"),  # array scalar with structured dtype.
        np.array((1.0, 2), dtype="f8,i4")[()],  # numpy void.
        np.array((1.0, 2.0), dtype="f8,f8") * u.s,  # Quantity structured scalar.
        [
            ((1.0, 2.0, 3.0), (4.0, 5.0, 6.0)),  # Quantity with structured unit.
            ((11.0, 12.0, 13.0), (14.0, 15.0, 16.0)),
        ]
        * u.Unit("m, m/s"),
        np.array(
            [
                ((1.0, 2.0, 3.0), (4.0, 5.0, 6.0)),
                ((11.0, 12.0, 13.0), (14.0, 15.0, 16.0)),
            ],
            dtype=[("p", "3f8"), ("v", "3f8")],
        )
        * u.Unit("m, m/s"),
    ],
)
def test_ndarray_subclasses(c):
    cy = load(dump(c))

    assert np.all(c == cy)
    assert c.shape == cy.shape
    assert c.dtype == cy.dtype
    assert type(c) is type(cy)

    cc = "C_CONTIGUOUS"
    fc = "F_CONTIGUOUS"
    if c.flags[cc] or c.flags[fc]:
        assert c.flags[cc] == cy.flags[cc]
        assert c.flags[fc] == cy.flags[fc]
    else:
        # Original was not contiguous but round-trip version
        # should be c-contig.
        assert cy.flags[cc]

    if hasattr(c, "unit"):
        assert c.unit == cy.unit


def compare_coord(c, cy, has_data=True):
    assert c.shape == cy.shape
    if hasattr(c, "frame"):
        assert c.frame.name == cy.frame.name
    else:
        assert c.name == cy.name

    assert list(c.frame_attributes) == list(cy.frame_attributes)
    for attr in c.frame_attributes:
        assert getattr(c, attr) == getattr(cy, attr)

    assert list(c.representation_component_names) == list(
        cy.representation_component_names
    )
    if has_data:
        for attr in c.representation_component_names:
            assert np.all(getattr(c, attr) == getattr(cy, attr))


def test_skycoord_galactocentric():
    """Integration test for #18526 from https://stackoverflow.com/q/79735659/323631"""
    sc = SkyCoord(
        x=1 * u.kpc,
        y=2 * u.kpc,
        z=3 * u.kpc,
        v_x=4 * u.km / u.s,
        v_y=5 * u.km / u.s,
        v_z=6 * u.km / u.s,
        frame="galactocentric",
    )
    scr = load(dump(sc))
    compare_coord(sc, scr)


@pytest.mark.parametrize("frame", ["fk4", "altaz"])
def test_skycoord(frame):
    c = SkyCoord(
        [[1, 2], [3, 4]],
        [[5, 6], [7, 8]],
        unit="deg",
        frame=frame,
        obstime=Time("2016-01-02"),
        location=EarthLocation(1000, 2000, 3000, unit=u.km),
    )
    cy = load(dump(c))
    compare_coord(c, cy)


@pytest.mark.parametrize(
    "rep",
    [
        CartesianRepresentation(1 * u.m, 2.0 * u.m, 3.0 * u.m),
        SphericalRepresentation(
            [[1, 2], [3, 4]] * u.deg, [[5, 6], [7, 8]] * u.deg, 10 * u.pc
        ),
        UnitSphericalRepresentation(0 * u.deg, 10 * u.deg),
        SphericalCosLatDifferential(
            [[1.0], [2.0]] * u.mas / u.yr,
            [4.0, 5.0] * u.mas / u.yr,
            [[[10]], [[20]]] * u.km / u.s,
        ),
        CartesianDifferential([10, 20, 30] * u.km / u.s),
        CartesianRepresentation(
            [1, 2, 3] * u.m,
            differentials=CartesianDifferential([10, 20, 30] * u.km / u.s),
        ),
        SphericalRepresentation(
            [[1, 2], [3, 4]] * u.deg,
            [[5, 6], [7, 8]] * u.deg,
            10 * u.pc,
            differentials={
                "s": SphericalDifferential(
                    [[0.0, 1.0], [2.0, 3.0]] * u.mas / u.yr,
                    [[4.0, 5.0], [6.0, 7.0]] * u.mas / u.yr,
                    10 * u.km / u.s,
                )
            },
        ),
    ],
)
def test_representations(rep):
    rrep = load(dump(rep))
    assert np.all(representation_equal(rrep, rep))


# Note: consistent test order (e.g. sorting) needed for parallel testing.
frame_clss = sorted(
    [cls for cls in frame_transform_graph.frame_set if cls.__name__ in dir(coords)],
    key=lambda x: x.__name__,
)


@pytest.mark.parametrize("frame_cls", frame_clss)
def test_frames(frame_cls):
    """Test that bare instances of built-in frames round-trip through YAML

    This excludes dynamically-created SkyOffset frames like ``abc.SkyOffsetAltAz``.
    This one in particular fails tests since it tries to construct an ``AltAz``
    instance. Possibly related to https://github.com/astropy/astropy/issues/10157.
    """
    frame = frame_cls()
    frame_dump = dump(frame)
    frame_rt = load(frame_dump)
    compare_coord(frame, frame_rt, has_data=False)


def _get_time():
    t = Time(
        [[1], [2]], format="cxcsec", location=EarthLocation(1000, 2000, 3000, unit=u.km)
    )
    t.format = "iso"
    t.precision = 5
    t.delta_ut1_utc = np.array([[3.0], [4.0]])
    t.delta_tdb_tt = np.array([[5.0], [6.0]])
    t.out_subfmt = "date_hm"

    return t


def compare_time(t, ty):
    assert type(t) is type(ty)
    assert np.all(t == ty)
    for attr in (
        "shape",
        "jd1",
        "jd2",
        "format",
        "scale",
        "precision",
        "in_subfmt",
        "out_subfmt",
        "location",
        "delta_ut1_utc",
        "delta_tdb_tt",
    ):
        assert np.all(getattr(t, attr) == getattr(ty, attr))


def test_time():
    t = _get_time()
    ty = load(dump(t))
    compare_time(t, ty)


def test_timedelta():
    t = _get_time()
    dt = t - t + 0.1234556 * u.s
    dty = load(dump(dt))

    assert type(dt) is type(dty)
    for attr in ("shape", "jd1", "jd2", "format", "scale"):
        assert np.all(getattr(dt, attr) == getattr(dty, attr))


def test_serialized_column():
    sc = SerializedColumn({"name": "hello", "other": 1, "other2": 2.0})
    scy = load(dump(sc))

    assert sc == scy


def test_load_all():
    t = _get_time()
    unit = u.m / u.s
    c = SkyCoord(
        [[1, 2], [3, 4]],
        [[5, 6], [7, 8]],
        unit="deg",
        frame="fk4",
        obstime=Time("2016-01-02"),
        location=EarthLocation(1000, 2000, 3000, unit=u.km),
    )

    # Make a multi-document stream
    out = "---\n" + dump(t) + "---\n" + dump(unit) + "---\n" + dump(c)

    ty, unity, cy = list(load_all(out))

    compare_time(t, ty)
    compare_coord(c, cy)
    assert unity == unit


def test_ecsv_astropy_objects_in_meta():
    """
    Test that astropy core objects in ``meta`` are serialized.
    """
    t = QTable([[1, 2] * u.m, [4, 5]], names=["a", "b"])
    tm = _get_time()
    c = SkyCoord(
        [[1, 2], [3, 4]],
        [[5, 6], [7, 8]],
        unit="deg",
        frame="fk4",
        obstime=Time("2016-01-02"),
        location=EarthLocation(1000, 2000, 3000, unit=u.km),
    )
    unit = u.m / u.s

    t.meta = {"tm": tm, "c": c, "unit": unit}
    out = StringIO()
    t.write(out, format="ascii.ecsv")
    t2 = QTable.read(out.getvalue(), format="ascii.ecsv")

    compare_time(tm, t2.meta["tm"])
    compare_coord(c, t2.meta["c"])
    assert t2.meta["unit"] == unit


@pytest.mark.parametrize(
    "obj",
    [
        np.array([1, 2, 3], dtype=object),
        np.array([(1, 2)], dtype=[("a", "i4"), ("b", "O")]),
        np.array((1, 2), dtype=[("a", "i4"), ("b", "O")])[()],  # numpy void.
    ],
)
def test_yaml_dump_of_object_arrays_fail(obj):
    """Test that dumping arrays containing objects fails."""
    with pytest.raises(TypeError, match="cannot serialize"):
        dump(obj)


def test_yaml_load_of_object_arrays_fail():
    """Test that dumping and loading object arrays fails.

    The string to load was obtained by suppressing the exception and dumping
    ``np.array([1, 2, 3], dtype=object)`` to a yaml file.
    """
    with pytest.raises(TypeError, match="cannot load numpy array"):
        load(
            """!numpy.ndarray
            buffer: !!binary |
              WndBQUFISUFBQUJwQUFBQQ==
            dtype: object
            order: C
            shape: !!python/tuple [3]"""
        )


# A plain and a nested structured object dtype for each of the ndarray and void
# constructors. Each buffer holds an invalid pointer, so if a guard is missing, these
# can crash the interpreter instead of failing the test.
BAD_DTYPE_YAML = [
    "!numpy.void {dtype: O, buffer: QUFBQUFBQUE=}",
    "!numpy.void {dtype: [!!python/tuple [a, [!!python/tuple [b, O]]]], buffer: QUFBQUFBQUE=}",
    "!numpy.ndarray {dtype: O, shape: [1], buffer: QUFBQUFBQUE=, order: C}",
    (
        "!numpy.ndarray {dtype: [!!python/tuple [a, [!!python/tuple [b, O]]]], shape: [1], "
        "buffer: QUFBQUFBQUE=, order: C}"
    ),
]


@pytest.mark.parametrize("text", BAD_DTYPE_YAML)
def test_yaml_load_refuses_object_dtype(text):
    """Object arrays must not be built from a buffer supplied by the YAML."""
    with pytest.raises(TypeError, match="cannot load numpy array with object dtype"):
        load(text)


def test_ecsv_read_refuses_object_dtype_in_meta():
    """Table metadata is the route by which an untrusted file reaches the YAML loader."""
    ecsv = """\
# %ECSV 1.0
# ---
# datatype:
# - {name: a, datatype: int64}
# meta: {bad: !numpy.void {dtype: O, buffer: QUFBQUFBQUE=}}
# schema: astropy-2.0
a
1
"""
    with pytest.raises(InconsistentTableError, match="unable to parse yaml") as exc:
        Table.read(ecsv, format="ascii.ecsv")
    assert isinstance(exc.value.__cause__.__cause__, TypeError)


@pytest.mark.parametrize(
    "obj",
    [
        np.array([1.5, 2.5]).reshape(2, 1),
        np.array([1.5, 2.5, 3.5, 4.5]).reshape(2, 2, order="F"),
        np.array(["a", "bc"]),
        np.array([(1, 2.5)], dtype=[("a", "i4"), ("b", "f8")]),
        np.array(
            [(1, (2.5, 3))], dtype=[("a", "i4"), ("b", [("c", "f8"), ("d", "i2")])]
        ),
        np.array([(1, [2, 3])], dtype=[("a", "i4"), ("b", "f8", (2,))]),
        np.array((1, 2.5), dtype=[("a", "i4"), ("b", "f8")])[()],  # numpy void.
    ],
)
def test_yaml_round_trip_without_objects(obj):
    """Dtypes with no objects, in particular structured ones, must still load."""
    result = load(dump(obj))
    assert result.dtype == obj.dtype
    assert result.shape == obj.shape
    assert result.tobytes() == obj.tobytes()


# "ABCDEFGHI" is a 9-byte buffer. Each of these describes an array that does not fit
# in it.
OUT_OF_BOUNDS_YAML = [
    "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [8], offset: -4}",
    "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [8], offset: -100000000}",
    "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [8], offset: 2}",
    "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [0], offset: 10}",
    "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [4], strides: [3]}",
    "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [4], strides: [-1]}",
    "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [4], strides: [1], offset: -2}",
    "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [4], strides: [0], offset: -2}",
    "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [2], strides: [-100], offset: 8}",
    "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [2], strides: [1, 1]}",
    "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [-1]}",
    # numpy itself accepts these two: its C arithmetic wraps around. An offset of
    # 2**63 - 8 with 8 bytes of data makes offset + nbytes reach 2**63 and wrap, and
    # three strides of about 2**62 that sum to 2**64 make the stride extent wrap to 0.
    (
        "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [8], "
        "offset: 9223372036854775800}"
    ),
    (
        "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [2, 2, 2], "
        "strides: [4611687117939015680, 4611686018427387904, 9223370937343148032]}"
    ),
    # A stride of 0 is in bounds, but describes more data than the buffer holds.
    "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [10], strides: [0]}",
    (
        "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: float64, shape: [1000000000], "
        "strides: [0]}"
    ),
    "!numpy.void {buffer: QUJDREVGR0hJ, dtype: uint8, offset: -3}",
    "!numpy.void {buffer: QUJDREVGR0hJ, dtype: uint8, offset: 9}",
    "!numpy.void {buffer: QUJDREVGR0hJ, dtype: 'S2', offset: 8}",
]


@pytest.mark.parametrize("text", OUT_OF_BOUNDS_YAML)
def test_yaml_load_refuses_out_of_bounds_array(text):
    """An offset or strides from the YAML must describe an array inside the buffer."""
    with pytest.raises(ValueError, match="numpy array"):
        load(text)


@pytest.mark.parametrize("dtype", ["S0", "U0", "V0"])
@pytest.mark.parametrize(
    "text",
    [
        "!numpy.ndarray {{buffer: QUJDREVGR0hJ, dtype: {}, shape: [1]}}",
        "!numpy.ndarray {{buffer: QUJDREVGR0hJ, dtype: {}, shape: [1000000000]}}",
        "!numpy.ndarray {{buffer: QUJDREVGR0hJ, dtype: {}, shape: [4], strides: [0]}}",
        "!numpy.ndarray {{buffer: '', dtype: {}, shape: [2, 3]}}",
        "!numpy.void {{buffer: QUJDREVGR0hJ, dtype: {}}}",
    ],
)
def test_yaml_load_refuses_zero_itemsize_array(text, dtype):
    """The buffer cannot limit the size of an array whose items take no space."""
    with pytest.raises(ValueError, match="numpy array .* item size of zero"):
        load(text.format(dtype))


@pytest.mark.parametrize("dtype", ["S0", "U0", "V0"])
@pytest.mark.parametrize("shape", ["[0]", "[3, 0]"])
def test_yaml_load_empty_zero_itemsize_array(dtype, shape):
    """An empty array with a zero item size is still accepted."""
    text = f"!numpy.ndarray {{buffer: '', dtype: {dtype}, shape: {shape}}}"
    result = load(text)
    assert result.dtype == np.dtype(dtype)
    assert result.size == 0


@pytest.mark.parametrize(
    "text",
    [
        "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [8], bogus: 1}",
        "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [8], 1: 2}",
        "!numpy.void {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [2]}",
        "!numpy.void {buffer: QUJDREVGR0hJ, dtype: uint8, strides: []}",
    ],
)
def test_yaml_load_refuses_unknown_keys(text):
    with pytest.raises(TypeError, match="unexpected key"):
        load(text)


@pytest.mark.parametrize(
    "text, expected",
    [
        (
            "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [8], offset: 1}",
            b"BCDEFGHI",
        ),
        (
            "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [4], strides: [2]}",
            b"ACEG",
        ),
        (
            (
                "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [4], "
                "strides: [-1], offset: 3}"
            ),
            b"DCBA",
        ),
        (
            (
                "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [2, 2], "
                "strides: [1, 4], order: C}"
            ),
            b"AEBF",
        ),
        (
            "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [0], offset: 9}",
            b"",
        ),
        (
            (
                "!numpy.ndarray {buffer: QUJDREVGR0hJ, dtype: uint8, shape: [9], "
                "strides: [0], offset: 2}"
            ),
            b"CCCCCCCCC",
        ),
        ("!numpy.void {buffer: QUJDREVGR0hJ, dtype: 'S2', offset: 7}", b"HI"),
    ],
)
def test_yaml_load_in_bounds_offset_and_strides(text, expected):
    """Offsets and strides that stay inside the buffer are still accepted."""
    assert load(text).tobytes() == expected


@pytest.mark.parametrize("offset", [-4, -100000000])
def test_ecsv_read_refuses_negative_offset_in_meta(offset):
    """A bad offset in the ECSV metadata is refused when the table is read."""
    ecsv = f"""\
# %ECSV 1.0
# ---
# datatype:
# - {{name: x, datatype: int64}}
# meta: !!omap
# - bad: !numpy.ndarray
#     buffer: QUJDREVGR0hJ
#     dtype: uint8
#     order: C
#     shape: [8]
#     offset: {offset}
# schema: astropy-2.0
x
1
2
"""
    with pytest.raises(InconsistentTableError, match="unable to parse yaml") as exc:
        Table.read(ecsv, format="ascii.ecsv")
    assert isinstance(exc.value.__cause__.__cause__, ValueError)
