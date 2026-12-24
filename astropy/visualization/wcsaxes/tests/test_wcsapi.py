# Licensed under a 3-clause BSD style license - see LICENSE.rst

import warnings
from copy import deepcopy
from textwrap import dedent

import numpy as np
import pytest
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.transforms import Affine2D, IdentityTransform

from astropy import units as u
from astropy.coordinates import FK5, ICRS, AltAz, SkyCoord
from astropy.io import fits
from astropy.tests.figures import figure_test
from astropy.tests.helper import assert_quantity_allclose
from astropy.time import Time
from astropy.units import Quantity
from astropy.utils.data import get_pkg_data_filename
from astropy.visualization.wcsaxes.formatter_locator import AngleFormatterLocator
from astropy.visualization.wcsaxes.frame import RectangularFrame, RectangularFrame1D
from astropy.visualization.wcsaxes.wcsapi import (
    WCSPixel2WorldTransform,
    WCSWorld2PixelTransform,
    apply_slices,
    custom_ucd_coord_meta_mapping,
    transform_coord_meta_from_wcs,
    wcsapi_to_celestial_frame,
)
from astropy.wcs import WCS
from astropy.wcs.wcsapi import BaseLowLevelWCS, SlicedLowLevelWCS
from astropy.wcs.wcsapi.fitswcs import custom_ctype_to_ucd_mapping

WCS2D = WCS(naxis=2)
WCS2D.wcs.ctype = ["x", "y"]
WCS2D.wcs.cunit = ["km", "km"]
WCS2D.wcs.crpix = [614.5, 856.5]
WCS2D.wcs.cdelt = [6.25, 6.25]
WCS2D.wcs.crval = [0.0, 0.0]

WCS3D = WCS(naxis=3)
WCS3D.wcs.ctype = ["x", "y", "z"]
WCS3D.wcs.cunit = ["km", "km", "km"]
WCS3D.wcs.crpix = [614.5, 856.5, 333]
WCS3D.wcs.cdelt = [6.25, 6.25, 23]
WCS3D.wcs.crval = [0.0, 0.0, 1.0]


@pytest.fixture
def wcs_4d():
    header = dedent(
        """\
    WCSAXES =                    4 / Number of coordinate axes
    CRPIX1  =                  0.0 / Pixel coordinate of reference point
    CRPIX2  =                  0.0 / Pixel coordinate of reference point
    CRPIX3  =                  0.0 / Pixel coordinate of reference point
    CRPIX4  =                  5.0 / Pixel coordinate of reference point
    CDELT1  =                  0.4 / [min] Coordinate increment at reference point
    CDELT2  =                2E-11 / [m] Coordinate increment at reference point
    CDELT3  =   0.0027777777777778 / [deg] Coordinate increment at reference point
    CDELT4  =   0.0013888888888889 / [deg] Coordinate increment at reference point
    CUNIT1  = 'min'                / Units of coordinate increment and value
    CUNIT2  = 'm'                  / Units of coordinate increment and value
    CUNIT3  = 'deg'                / Units of coordinate increment and value
    CUNIT4  = 'deg'                / Units of coordinate increment and value
    CTYPE1  = 'TIME'               / Coordinate type code
    CTYPE2  = 'WAVE'               / Vacuum wavelength (linear)
    CTYPE3  = 'HPLT-TAN'           / Coordinate type codegnomonic projection
    CTYPE4  = 'HPLN-TAN'           / Coordinate type codegnomonic projection
    CRVAL1  =                  0.0 / [min] Coordinate value at reference point
    CRVAL2  =                  0.0 / [m] Coordinate value at reference point
    CRVAL3  =                  0.0 / [deg] Coordinate value at reference point
    CRVAL4  =                  0.0 / [deg] Coordinate value at reference point
    LONPOLE =                180.0 / [deg] Native longitude of celestial pole
    LATPOLE =                  0.0 / [deg] Native latitude of celestial pole
    """
    )
    return WCS(header=fits.Header.fromstring(header, sep="\n"))


@pytest.fixture
def cube_wcs():
    cube_header = get_pkg_data_filename("data/cube_header")
    header = fits.Header.fromtextfile(cube_header)
    return WCS(header=header)


def assert_item_equal(i1: object, i2: object) -> None:
    __tracebackhide__ = True
    assert type(i1) is type(i2)
    if type(i1) is Quantity and type(i2) is Quantity:
        assert_quantity_allclose(i1, i2)
    else:
        assert i1 == i2


def assert_dict_equal(d1: dict, d2: dict) -> None:
    __tracebackhide__ = True
    # note that key insertion order matters in this comparison
    assert list(d2.keys()) == list(d1.keys())
    for v1, v2 in zip(d1.values(), d2.values(), strict=True):
        assert type(v1) is type(v2)
        if isinstance(v1, dict):
            assert_dict_equal(v1, v2)
        elif isinstance(v1, list):
            for i1, i2 in zip(v1, v2, strict=True):
                assert_item_equal(i1, i2)
        else:
            assert_item_equal(v1, v2)


def test_shorthand_inversion():
    """
    Test that the Matplotlib subtraction shorthand for composing and inverting
    transformations works.
    """
    w1 = WCS(naxis=2)
    w1.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w1.wcs.crpix = [256.0, 256.0]
    w1.wcs.cdelt = [-0.05, 0.05]
    w1.wcs.crval = [120.0, -19.0]

    w2 = WCS(naxis=2)
    w2.wcs.ctype = ["RA---SIN", "DEC--SIN"]
    w2.wcs.crpix = [256.0, 256.0]
    w2.wcs.cdelt = [-0.05, 0.05]
    w2.wcs.crval = [235.0, +23.7]

    t1 = WCSWorld2PixelTransform(w1)
    t2 = WCSWorld2PixelTransform(w2)

    assert t1 - t2 == t1 + t2.inverted()
    assert t1 - t2 != t2.inverted() + t1
    assert t1 - t1 == IdentityTransform()


@pytest.mark.parametrize(
    "wcs_factory", [WCSPixel2WorldTransform, WCSWorld2PixelTransform]
)
def test_hashing(wcs_factory):
    w1 = wcs_factory(WCS2D)
    w2 = w1.inverted()
    assert hash(w1) != hash(w2)
    assert hash(w1) == hash(w2.inverted())


# We add Affine2D to catch the fact that in Matplotlib, having a Composite
# transform can end up in more strict requirements for the dimensionality.


def test_2d():
    world = np.ones((10, 2))

    w1 = WCSWorld2PixelTransform(WCS2D) + Affine2D()
    pixel = w1.transform(world)
    world_2 = w1.inverted().transform(pixel)

    np.testing.assert_allclose(world, world_2)


def test_3d():
    world = np.ones((10, 2))

    w1 = WCSWorld2PixelTransform(WCS3D[:, 0, :]) + Affine2D()
    pixel = w1.transform(world)
    world_2 = w1.inverted().transform(pixel)

    np.testing.assert_allclose(world[:, 0], world_2[:, 0])
    np.testing.assert_allclose(world[:, 1], world_2[:, 1])


def test_world2pixel_transform_empty_input_1d_wcs():
    # Regression test: transforming an empty array of world coordinates
    # should not crash for a 1-d WCS (e.g. RectangularFrame1D axes).
    wcs = WCS(naxis=1)
    wcs.wcs.ctype = ["WAVE"]
    wcs.wcs.crpix = [256.0]
    wcs.wcs.cdelt = [-0.05]
    wcs.wcs.crval = [50.0]
    wcs.wcs.set()

    fig = Figure()
    ax = fig.add_subplot(111, projection=wcs)
    transform = ax.get_transform("world")

    result = transform.transform_non_affine(np.zeros((0, 2)))
    assert result.shape == (0, 2)


def test_pixel2world_transform_empty_input_shape():
    # Regression test: the empty-input branch of the pixel->world transform
    # should return the same (N, dims) shape convention as the non-empty
    # branch, instead of a transposed (dims, N) shape.
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.crpix = [256.0, 256.0]
    wcs.wcs.cdelt = [-0.05, 0.05]
    wcs.wcs.crval = [120.0, -19.0]

    fig = Figure()
    ax = fig.add_subplot(111, projection=wcs)
    transform = ax.get_transform("world").inverted()

    result = transform.transform_non_affine(np.zeros((0, 2)))
    assert result.shape == (0, 2)


def test_pixel2world_transform_empty_input_1d_wcs():
    # Regression test: the pixel->world transform for a 1-d WCS should
    # return a 2-d (0, 1) shaped array for empty input, not a 3-d array.
    wcs = WCS(naxis=1)
    wcs.wcs.ctype = ["WAVE"]
    wcs.wcs.crpix = [256.0]
    wcs.wcs.cdelt = [-0.05]
    wcs.wcs.crval = [50.0]
    wcs.wcs.set()

    fig = Figure()
    ax = fig.add_subplot(111, projection=wcs)
    # ax.coords[i].transform is the documented public transform for a given
    # coordinate, and for a 1-d WCS is the bare pixel-to-world transform.
    transform = ax.coords[0].transform

    result = transform.transform_non_affine(np.zeros((0, 1)))
    assert result.shape == (0, 1)


def test_pixel2world_transform_wrong_dimension_message():
    # Regression test: the pixel->world transform validates the number of
    # *pixel* coordinates, so the error message should refer to pixel
    # coordinates, not world coordinates.
    wcs = WCS(naxis=1)
    wcs.wcs.ctype = ["WAVE"]
    wcs.wcs.crpix = [256.0]
    wcs.wcs.cdelt = [-0.05]
    wcs.wcs.crval = [50.0]
    wcs.wcs.set()

    fig = Figure()
    ax = fig.add_subplot(111, projection=wcs)
    transform = ax.get_transform("world").inverted()

    with pytest.raises(ValueError, match=r"Expected 1 pixel coordinates, got 2"):
        transform.transform_non_affine(np.ones((3, 2)))


def test_coord_type_from_ctype(cube_wcs):
    _, coord_meta = transform_coord_meta_from_wcs(
        cube_wcs, RectangularFrame, slices=(50, "y", "x")
    )

    axislabel_position = coord_meta["default_axislabel_position"]
    ticklabel_position = coord_meta["default_ticklabel_position"]
    ticks_position = coord_meta["default_ticks_position"]

    # These axes are swapped due to the pixel derivatives
    assert axislabel_position == ["#", "#", "#"]
    assert ticklabel_position == ["#", "#", "#"]
    assert ticks_position == ["#", "#", "#"]

    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["GLON-TAN", "GLAT-TAN"]
    wcs.wcs.crpix = [256.0] * 2
    wcs.wcs.cdelt = [-0.05] * 2
    wcs.wcs.crval = [50.0] * 2
    wcs.wcs.cname = ["Longitude", ""]
    wcs.wcs.set()

    _, coord_meta = transform_coord_meta_from_wcs(wcs, RectangularFrame)

    assert coord_meta["type"] == ["longitude", "latitude"]
    assert coord_meta["format_unit"] == [u.deg, u.deg]
    assert coord_meta["wrap"] == [None, None]
    assert coord_meta["default_axis_label"] == ["Longitude", "pos.galactic.lat"]
    assert coord_meta["name"] == [
        ("pos.galactic.lon", "glon-tan", "glon", "Longitude"),
        ("pos.galactic.lat", "glat-tan", "glat"),
    ]

    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["HPLN-TAN", "HPLT-TAN"]
    wcs.wcs.crpix = [256.0] * 2
    wcs.wcs.cdelt = [-0.05] * 2
    wcs.wcs.crval = [50.0] * 2
    wcs.wcs.set()

    _, coord_meta = transform_coord_meta_from_wcs(wcs, RectangularFrame)

    assert coord_meta["type"] == ["longitude", "latitude"]
    assert coord_meta["format_unit"] == [u.arcsec, u.arcsec]
    assert coord_meta["wrap"] == [180.0 * u.deg, None]

    _, coord_meta = transform_coord_meta_from_wcs(
        wcs, RectangularFrame, slices=("y", "x")
    )

    axislabel_position = coord_meta["default_axislabel_position"]
    ticklabel_position = coord_meta["default_ticklabel_position"]
    ticks_position = coord_meta["default_ticks_position"]

    # These axes should be swapped because of slices
    assert axislabel_position == ["#", "#"]
    assert ticklabel_position == ["#", "#"]
    assert ticks_position == ["brtl", "brtl"]

    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["HGLN-TAN", "HGLT-TAN"]
    wcs.wcs.crpix = [256.0] * 2
    wcs.wcs.cdelt = [-0.05] * 2
    wcs.wcs.crval = [50.0] * 2
    wcs.wcs.set()

    _, coord_meta = transform_coord_meta_from_wcs(wcs, RectangularFrame)

    assert coord_meta["type"] == ["longitude", "latitude"]
    assert coord_meta["format_unit"] == [u.deg, u.deg]
    assert coord_meta["wrap"] == [180.0 * u.deg, None]

    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["CRLN-TAN", "CRLT-TAN"]
    wcs.wcs.crpix = [256.0] * 2
    wcs.wcs.cdelt = [-0.05] * 2
    wcs.wcs.crval = [50.0] * 2
    wcs.wcs.set()

    _, coord_meta = transform_coord_meta_from_wcs(wcs, RectangularFrame)

    assert coord_meta["type"] == ["longitude", "latitude"]
    assert coord_meta["format_unit"] == [u.deg, u.deg]
    assert coord_meta["wrap"] == [360.0 * u.deg, None]

    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.crpix = [256.0] * 2
    wcs.wcs.cdelt = [-0.05] * 2
    wcs.wcs.crval = [50.0] * 2
    wcs.wcs.set()

    _, coord_meta = transform_coord_meta_from_wcs(wcs, RectangularFrame)

    assert coord_meta["type"] == ["longitude", "latitude"]
    assert coord_meta["format_unit"] == [u.hourangle, u.deg]
    assert coord_meta["wrap"] == [None, None]

    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["HHLN-TAN", "HHLT-TAN"]
    wcs.wcs.crpix = [256.0] * 2
    wcs.wcs.cdelt = [-0.05] * 2
    wcs.wcs.crval = [50.0] * 2
    wcs.wcs.set()

    custom_mapping = {
        "HHLN": "custom:pos.custom.lon",
        "HHLT": "custom:pos.custom.lat",
    }
    with custom_ctype_to_ucd_mapping(custom_mapping):
        _, coord_meta = transform_coord_meta_from_wcs(wcs, RectangularFrame)

    # Ensure these custom types get mapped to longitude and latitude
    assert coord_meta["type"] == ["longitude", "latitude"]
    assert coord_meta["format_unit"] == [u.deg, u.deg]
    assert coord_meta["wrap"] == [None, None]

    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["spam", "spam"]
    wcs.wcs.crpix = [256.0] * 2
    wcs.wcs.cdelt = [-0.05] * 2
    wcs.wcs.crval = [50.0] * 2
    wcs.wcs.set()

    _, coord_meta = transform_coord_meta_from_wcs(wcs, RectangularFrame)

    assert coord_meta["type"] == ["scalar", "scalar"]
    assert coord_meta["format_unit"] == [u.one, u.one]
    assert coord_meta["wrap"] == [None, None]

    myframe_mapping = {
        "custom:pos.myframe.lon": {
            "coord_wrap": 180.0 * u.deg,
            "format_unit": u.arcsec,
            "coord_type": "longitude",
        },
        "custom:pos.myframe.lat": {"format_unit": u.arcsec, "coord_type": "latitude"},
    }


def test_custom_coord_type_from_ctype():
    wcs = WCS(naxis=1)
    wcs.wcs.ctype = ["eggs"]
    wcs.wcs.cunit = ["deg"]

    custom_mapping = {
        "eggs": "custom:pos.eggs",
    }
    with custom_ctype_to_ucd_mapping(custom_mapping):
        fig = Figure()
        ax = fig.add_subplot(111, projection=wcs)
        assert ax.coords["eggs"].coord_type == "scalar"
        assert ax.coords["eggs"].coord_wrap == None
        assert ax.coords["eggs"].get_format_unit() == u.deg

        custom_meta = {
            "pos.eggs": {
                "coord_wrap": 360.0 * u.deg,
                "format_unit": u.arcsec,
                "coord_type": "longitude",
            }
        }
        with custom_ucd_coord_meta_mapping(custom_meta):
            ax = fig.add_subplot(111, projection=wcs)
            ax.coords
            assert ax.coords["eggs"].coord_type == "longitude"
            assert ax.coords["eggs"].coord_wrap == 360 * u.deg
            assert ax.coords["eggs"].get_format_unit() == u.arcsec

        fig = Figure()
        ax = fig.add_subplot(111, projection=wcs)
        assert ax.coords["eggs"].coord_type == "scalar"
        assert ax.coords["eggs"].coord_wrap == None
        assert ax.coords["eggs"].get_format_unit() == u.deg


def test_custom_coord_type_from_ctype_nested():
    from astropy.visualization.wcsaxes.wcsapi import (
        CUSTOM_UCD_COORD_META_MAPPING as global_state,  # noqa: N811
    )

    init_state = deepcopy(global_state)

    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["eggs", "spam"]
    wcs.wcs.cunit = ["deg", "deg"]

    custom_mapping = {
        "eggs": "custom:pos.eggs",
        "spam": "custom:pos.spam",
    }

    with custom_ctype_to_ucd_mapping(custom_mapping):
        fig = Figure()
        custom_meta_1 = {
            "pos.eggs": {
                "coord_wrap": 360.0 * u.deg,
                "format_unit": u.arcsec,
                "coord_type": "longitude",
            }
        }
        with custom_ucd_coord_meta_mapping(custom_meta_1):
            custom_meta_2 = {
                "pos.spam": {
                    "format_unit": u.deg,
                    "coord_type": "latitude",
                }
            }
            with custom_ucd_coord_meta_mapping(custom_meta_2):
                ax = fig.add_subplot(111, projection=wcs)
                ax.coords
                assert ax.coords["eggs"].coord_type == "longitude"
                assert ax.coords["eggs"].coord_wrap == 360 * u.deg
                assert ax.coords["eggs"].get_format_unit() == u.arcsec
                assert ax.coords["spam"].coord_type == "latitude"
                assert ax.coords["spam"].get_format_unit() == u.deg

        # Now test the mappings have been removed
        fig2 = Figure()
        ax = fig2.add_subplot(111, projection=wcs)
        assert ax.coords["eggs"].coord_type == "scalar"
        assert ax.coords["eggs"].coord_wrap == None
        assert ax.coords["eggs"].get_format_unit() == u.deg
        assert ax.coords["spam"].coord_type == "scalar"
        assert ax.coords["spam"].coord_wrap == None

    assert_dict_equal(global_state, init_state)


def test_custom_coord_type_1d_2d_wcs_overwrite():
    from astropy.visualization.wcsaxes.wcsapi import (
        CUSTOM_UCD_COORD_META_MAPPING as global_state,  # noqa: N811
    )

    init_state = deepcopy(global_state)

    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["HGLN-TAN", "HGLT-TAN"]
    wcs.wcs.crpix = [256.0] * 2
    wcs.wcs.cdelt = [-0.05] * 2
    wcs.wcs.crval = [50.0] * 2
    wcs.wcs.set()

    custom_meta = {
        "custom:pos.heliographic.stonyhurst.lon": {
            "format_unit": u.arcsec,
            # This also tests that we don't overwrite the custom meta with the
            # stock meta that will set to longitude when the UCD ends in lon
            "coord_type": "latitude",
        }
    }

    with pytest.raises(
        ValueError, match="pos.heliographic.stonyhurst.lon already exists"
    ):
        with custom_ucd_coord_meta_mapping(custom_meta):
            _, coord_meta = transform_coord_meta_from_wcs(wcs, RectangularFrame)

    assert_dict_equal(global_state, init_state)

    with custom_ucd_coord_meta_mapping(custom_meta, overwrite=True):
        _, coord_meta = transform_coord_meta_from_wcs(wcs, RectangularFrame)

    assert_dict_equal(global_state, init_state)
    assert coord_meta["type"] == ["latitude", "latitude"]
    assert coord_meta["format_unit"] == [u.arcsec, u.deg]
    assert coord_meta["wrap"] == [None, None]


def test_custom_ucd_coord_meta_mapping_partial_conflict():
    # Regression test: if a later key in the mapping conflicts with an
    # existing entry and overwrite=False, no keys from the mapping should
    # be added, including ones that come before the conflicting key.
    custom_meta = {
        "pos.newkey": {"coord_type": "longitude"},
        "pos.heliographic.stonyhurst.lon": {"coord_type": "latitude"},
    }

    with pytest.raises(
        ValueError, match="pos.heliographic.stonyhurst.lon already exists"
    ):
        with custom_ucd_coord_meta_mapping(custom_meta):
            pass

    # If the failed call above had already registered "pos.newkey", then
    # registering it again with overwrite=False would raise; it must not.
    with custom_ucd_coord_meta_mapping({"pos.newkey": {"coord_type": "longitude"}}):
        pass


def test_custom_ucd_coord_meta_mapping_duplicate_key():
    # A mapping containing both 'custom:X' and 'X' defines the same UCD
    # twice and should raise instead of silently keeping the last value.
    custom_meta = {
        "custom:pos.eggs": {"coord_type": "longitude"},
        "pos.eggs": {"coord_type": "latitude"},
    }

    with pytest.raises(ValueError, match="specified more than once"):
        with custom_ucd_coord_meta_mapping(custom_meta):
            pass


class LowLevelWCSRANonInternedDeg(BaseLowLevelWCS):
    # APE 14 WCS whose RA axis unit is equal to but not the interned u.deg
    # singleton, to test that the hourangle format-unit override does not
    # rely on object identity.

    @property
    def pixel_n_dim(self):
        return 2

    @property
    def world_n_dim(self):
        return 2

    @property
    def world_axis_physical_types(self):
        return ["pos.eq.ra", "pos.eq.dec"]

    @property
    def world_axis_units(self):
        return ["1 deg", "1 deg"]

    @property
    def world_axis_names(self):
        return ["RA", "DEC"]

    def pixel_to_world_values(self, *pixel_arrays):
        return pixel_arrays

    def world_to_pixel_values(self, *world_arrays):
        return world_arrays

    @property
    def world_axis_object_components(self):
        return [
            ("celestial", 0, "spherical.lon.degree"),
            ("celestial", 1, "spherical.lat.degree"),
        ]

    @property
    def world_axis_object_classes(self):
        return {"celestial": (SkyCoord, (), {"unit": "deg"})}


def test_coord_type_ra_non_interned_deg_unit():
    # Regression test: the RA -> hourangle format-unit override should not
    # rely on axis_unit being the interned u.deg singleton.
    assert u.Unit("1 deg") == u.deg
    assert u.Unit("1 deg") is not u.deg

    _, coord_meta = transform_coord_meta_from_wcs(
        LowLevelWCSRANonInternedDeg(), RectangularFrame
    )

    assert coord_meta["type"] == ["longitude", "latitude"]
    assert coord_meta["format_unit"] == [u.hourangle, u.Unit("1 deg")]


class LowLevelWCSAltAz(BaseLowLevelWCS):
    def __init__(self, physical_types):
        self._physical_types = physical_types

    @property
    def pixel_n_dim(self):
        return 2

    @property
    def world_n_dim(self):
        return 2

    @property
    def world_axis_physical_types(self):
        return self._physical_types

    @property
    def world_axis_units(self):
        return ["deg", "deg"]

    @property
    def world_axis_names(self):
        return ["Azimuth", "Altitude"]

    def pixel_to_world_values(self, *pixel_arrays):
        return pixel_arrays

    def world_to_pixel_values(self, *world_arrays):
        return world_arrays

    @property
    def world_axis_object_components(self):
        return [
            ("celestial", 0, "spherical.lon.degree"),
            ("celestial", 1, "spherical.lat.degree"),
        ]

    @property
    def world_axis_object_classes(self):
        return {"celestial": (SkyCoord, (), {"frame": AltAz(), "unit": "deg"})}


@pytest.mark.parametrize(
    "physical_types",
    [
        ["pos.az.azi", "pos.az.alt"],
        ["pos.az", "pos.az.alt"],
        ["custom:pos.altaz.az", "custom:pos.altaz.alt"],
    ],
)
def test_coord_type_altaz(physical_types):
    # Regression test for gh-21133: azimuth should map to longitude (with
    # wrapping and AngleFormatterLocator) and altitude to latitude.
    wcs = LowLevelWCSAltAz(physical_types)
    _, coord_meta = transform_coord_meta_from_wcs(wcs, RectangularFrame)

    assert coord_meta["type"] == ["longitude", "latitude"]
    assert coord_meta["format_unit"] == [u.deg, u.deg]
    assert coord_meta["wrap"] == [None, None]

    fig = Figure()
    ax = fig.add_subplot(111, projection=wcs)
    assert ax.coords[0].coord_type == "longitude"
    assert ax.coords[0].coord_wrap == 360 * u.deg
    assert isinstance(ax.coords[0]._formatter_locator, AngleFormatterLocator)
    assert ax.coords[1].coord_type == "latitude"
    assert ax.coords[1].coord_wrap is None
    assert isinstance(ax.coords[1]._formatter_locator, AngleFormatterLocator)


def test_coord_type_1d_1d_wcs():
    wcs = WCS(naxis=1)
    wcs.wcs.ctype = ["WAVE"]
    wcs.wcs.crpix = [256.0]
    wcs.wcs.cdelt = [-0.05]
    wcs.wcs.crval = [50.0]
    wcs.wcs.set()

    _, coord_meta = transform_coord_meta_from_wcs(wcs, RectangularFrame1D)

    assert coord_meta["type"] == ["scalar"]
    assert coord_meta["format_unit"] == [u.m]
    assert coord_meta["wrap"] == [None]


def test_coord_type_1d_2d_wcs_correlated():
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["GLON-TAN", "GLAT-TAN"]
    wcs.wcs.crpix = [256.0] * 2
    wcs.wcs.cdelt = [-0.05] * 2
    wcs.wcs.crval = [50.0] * 2
    wcs.wcs.set()

    _, coord_meta = transform_coord_meta_from_wcs(
        wcs, RectangularFrame1D, slices=("x", 0)
    )

    assert coord_meta["type"] == ["longitude", "latitude"]
    assert coord_meta["format_unit"] == [u.deg, u.deg]
    assert coord_meta["wrap"] == [None, None]
    assert coord_meta["visible"] == [True, True]


def test_coord_type_1d_2d_wcs_uncorrelated():
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["WAVE", "UTC"]
    wcs.wcs.crpix = [256.0] * 2
    wcs.wcs.cdelt = [-0.05] * 2
    wcs.wcs.crval = [50.0] * 2
    wcs.wcs.cunit = ["nm", "s"]
    wcs.wcs.set()

    _, coord_meta = transform_coord_meta_from_wcs(
        wcs, RectangularFrame1D, slices=("x", 0)
    )

    assert coord_meta["type"] == ["scalar", "scalar"]
    assert coord_meta["format_unit"] == [u.m, u.s]
    assert coord_meta["wrap"] == [None, None]
    assert coord_meta["visible"] == [True, False]


def test_coord_meta_4d(wcs_4d):
    _, coord_meta = transform_coord_meta_from_wcs(
        wcs_4d, RectangularFrame, slices=(0, 0, "x", "y")
    )

    axislabel_position = coord_meta["default_axislabel_position"]
    ticklabel_position = coord_meta["default_ticklabel_position"]
    ticks_position = coord_meta["default_ticks_position"]

    assert axislabel_position == ["", "", "#", "#"]
    assert ticklabel_position == ["", "", "#", "#"]
    assert ticks_position == ["", "", "brtl", "brtl"]


def test_coord_meta_4d_line_plot(wcs_4d):
    _, coord_meta = transform_coord_meta_from_wcs(
        wcs_4d, RectangularFrame1D, slices=(0, 0, 0, "x")
    )

    axislabel_position = coord_meta["default_axislabel_position"]
    ticklabel_position = coord_meta["default_ticklabel_position"]
    ticks_position = coord_meta["default_ticks_position"]

    # These axes are swapped due to the pixel derivatives
    assert axislabel_position == ["", "", "#", "#"]
    assert ticklabel_position == ["", "", "#", "#"]
    assert ticks_position == ["", "", "#", "#"]


@pytest.fixture
def sub_wcs(wcs_4d, wcs_slice):
    return SlicedLowLevelWCS(wcs_4d, wcs_slice)


@pytest.mark.parametrize(
    ("wcs_slice", "wcsaxes_slices", "world_map", "ndim"),
    [
        (np.s_[...], [0, 0, "x", "y"], (2, 3), 2),
        (np.s_[...], [0, "x", 0, "y"], (1, 2, 3), 3),
        (np.s_[...], ["x", 0, 0, "y"], (0, 2, 3), 3),
        (np.s_[...], ["x", "y", 0, 0], (0, 1), 2),
        (np.s_[:, :, 0, :], [0, "x", "y"], (1, 2), 2),
        (np.s_[:, :, 0, :], ["x", 0, "y"], (0, 1, 2), 3),
        (np.s_[:, :, 0, :], ["x", "y", 0], (0, 1, 2), 3),
        (np.s_[:, 0, :, :], ["x", "y", 0], (0, 1), 2),
    ],
)
def test_apply_slices(sub_wcs, wcs_slice, wcsaxes_slices, world_map, ndim):
    transform_wcs, _, out_world_map = apply_slices(sub_wcs, wcsaxes_slices)
    assert transform_wcs.world_n_dim == ndim

    assert out_world_map == world_map


# parametrize here to pass to the fixture
@pytest.mark.parametrize("wcs_slice", [np.s_[:, :, 0, :]])
def test_sliced_ND_input(wcs_4d, sub_wcs, wcs_slice):
    slices_wcsaxes = [0, "x", "y"]
    fig = Figure()

    for sub_wcs_ in (sub_wcs, SlicedLowLevelWCS(wcs_4d, wcs_slice)):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=FutureWarning)
            _, coord_meta = transform_coord_meta_from_wcs(
                sub_wcs_, RectangularFrame, slices=slices_wcsaxes
            )

        assert all(len(x) == 3 for x in coord_meta.values())

        assert coord_meta["name"] == [
            "time",
            ("custom:pos.helioprojective.lat", "hplt-tan", "hplt"),
            ("custom:pos.helioprojective.lon", "hpln-tan", "hpln"),
        ]
        assert coord_meta["type"] == ["scalar", "latitude", "longitude"]
        assert coord_meta["wrap"] == [None, None, 180.0 * u.deg]
        assert coord_meta["unit"] == [u.Unit("min"), u.Unit("deg"), u.Unit("deg")]
        assert coord_meta["visible"] == [False, True, True]
        assert coord_meta["format_unit"] == [
            u.Unit("min"),
            u.Unit("arcsec"),
            u.Unit("arcsec"),
        ]
        assert coord_meta["default_axislabel_position"] == ["", "#", "#"]
        assert coord_meta["default_ticklabel_position"] == ["", "#", "#"]
        assert coord_meta["default_ticks_position"] == ["", "brtl", "brtl"]

        # Validate the axes initialize correctly
        fig.clear()
        fig.add_subplot(projection=sub_wcs_, slices=slices_wcsaxes)


class LowLevelWCS5D(BaseLowLevelWCS):
    pixel_dim = 2

    @property
    def pixel_n_dim(self):
        return self.pixel_dim

    @property
    def world_n_dim(self):
        return 5

    @property
    def world_axis_physical_types(self):
        return [
            "em.freq",
            "time",
            "pos.eq.ra",
            "pos.eq.dec",
            "phys.polarization.stokes",
        ]

    @property
    def world_axis_units(self):
        return ["Hz", "day", "deg", "deg", ""]

    @property
    def world_axis_names(self):
        return ["Frequency", "", "RA", "DEC", ""]

    def pixel_to_world_values(self, *pixel_arrays):
        pixel_arrays = (list(pixel_arrays) * 3)[:-1]  # make list have 5 elements
        return [
            np.asarray(pix) * scale
            for pix, scale in zip(pixel_arrays, [10, 0.2, 0.4, 0.39, 2])
        ]

    def world_to_pixel_values(self, *world_arrays):
        world_arrays = world_arrays[:2]  # make list have 2 elements
        return [
            np.asarray(world) / scale for world, scale in zip(world_arrays, [10, 0.2])
        ]

    @property
    def world_axis_object_components(self):
        return [
            ("freq", 0, "value"),
            ("time", 0, "mjd"),
            ("celestial", 0, "spherical.lon.degree"),
            ("celestial", 1, "spherical.lat.degree"),
            ("stokes", 0, "value"),
        ]

    @property
    def world_axis_object_classes(self):
        return {
            "celestial": (SkyCoord, (), {"unit": "deg"}),
            "time": (Time, (), {"format": "mjd"}),
            "freq": (Quantity, (), {"unit": "Hz"}),
            "stokes": (Quantity, (), {"unit": "one"}),
        }


def test_edge_axes():
    # Check that axes on the edge of a spherical projection are shown properly
    # (see https://github.com/astropy/astropy/issues/10441)
    shape = [180, 360]
    data = np.random.rand(*shape)
    header = {
        "wcsaxes": 2,
        "crpix1": 180.5,
        "crpix2": 90.5,
        "cdelt1": 1.0,
        "cdelt2": 1.0,
        "cunit1": "deg",
        "cunit2": "deg",
        "ctype1": "CRLN-CAR",
        "ctype2": "CRLT-CAR",
        "crval1": 0.0,
        "crval2": 0.0,
        "lonpole": 0.0,
        "latpole": 90.0,
    }
    wcs = WCS(header)
    fig = Figure()
    canvas = FigureCanvasAgg(fig)
    ax = fig.add_axes([0.1, 0.1, 0.8, 0.8], projection=wcs)
    ax.imshow(data, origin="lower")
    # By default the x- and y- axes should be drawn
    lon = ax.coords[0]
    lat = ax.coords[1]
    canvas.draw()
    np.testing.assert_equal(
        lon._ticks.world["b"], np.array([90.0, 180.0, 180.0, 270.0, 0.0])
    )
    np.testing.assert_equal(
        lat._ticks.world["l"], np.array([-90.0, -60.0, -30.0, 0.0, 30.0, 60.0, 90.0])
    )


def test_coord_meta_wcsapi():
    wcs = LowLevelWCS5D()
    wcs.pixel_dim = 5
    _, coord_meta = transform_coord_meta_from_wcs(
        wcs, RectangularFrame, slices=[0, 0, "x", "y", 0]
    )

    assert coord_meta["name"] == [
        ("em.freq", "Frequency"),
        "time",
        ("pos.eq.ra", "RA"),
        ("pos.eq.dec", "DEC"),
        "phys.polarization.stokes",
    ]
    assert coord_meta["type"] == ["scalar", "scalar", "longitude", "latitude", "scalar"]
    assert coord_meta["wrap"] == [None, None, None, None, None]
    assert coord_meta["unit"] == [
        u.Unit("Hz"),
        u.Unit("d"),
        u.Unit("deg"),
        u.Unit("deg"),
        u.one,
    ]
    assert coord_meta["visible"] == [True, True, True, True, True]
    assert coord_meta["format_unit"] == [
        u.Unit("Hz"),
        u.Unit("d"),
        u.Unit("hourangle"),
        u.Unit("deg"),
        u.one,
    ]
    assert coord_meta["default_axislabel_position"] == ["#", "#", "#", "#", "#"]
    assert coord_meta["default_ticklabel_position"] == ["#", "#", "#", "#", "#"]
    assert coord_meta["default_ticks_position"] == ["#", "#", "#", "#", "#"]
    assert coord_meta["default_axis_label"] == [
        "Frequency",
        "time",
        "RA",
        "DEC",
        "phys.polarization.stokes",
    ]


@figure_test
def test_wcsapi_5d_with_names():
    # Test for plotting image and also setting values of ticks
    fig = Figure(figsize=(6, 6))
    ax = fig.add_axes([0.1, 0.1, 0.8, 0.8], projection=LowLevelWCS5D())
    ax.set_xlim(-0.5, 148.5)
    ax.set_ylim(-0.5, 148.5)
    return fig


class LowLevelWCSCelestial2D(BaseLowLevelWCS):
    # APE 14 WCS that has celestial coordinates that are deliberately not in degrees

    @property
    def pixel_n_dim(self):
        return 2

    @property
    def world_n_dim(self):
        return 2

    @property
    def world_axis_physical_types(self):
        return [
            "pos.eq.ra",
            "pos.eq.dec",
        ]

    @property
    def world_axis_units(self):
        return ["arcsec", "arcsec"]

    @property
    def world_axis_names(self):
        return ["RA", "DEC"]

    # Since the units are in arcsec, we can just go for an identity transform
    # where 1 pixel = 1" since this is not completely unrealistic

    def pixel_to_world_values(self, *pixel_arrays):
        return pixel_arrays

    def world_to_pixel_values(self, *world_arrays):
        return world_arrays

    @property
    def world_axis_object_components(self):
        return [
            ("celestial", 0, "spherical.lon.arcsec"),
            ("celestial", 1, "spherical.lat.arcsec"),
        ]

    @property
    def world_axis_object_classes(self):
        return {
            "celestial": (SkyCoord, (), {"unit": "arcsec"}),
        }


@figure_test
def test_wcsapi_2d_celestial_arcsec():
    # Regression test for plot_coord/scatter_coord/text_coord with celestial WCS that is not in degrees
    fig = Figure(figsize=(6, 6))
    ax = fig.add_axes([0.15, 0.1, 0.8, 0.8], projection=LowLevelWCSCelestial2D())
    ax.set_xlim(-0.5, 200.5)
    ax.set_ylim(-0.5, 200.5)
    ax.coords[0].set_format_unit("arcsec")
    ax.plot_coord(SkyCoord([50, 150], [100, 100], unit="arcsec"), "ro")
    ax.scatter_coord(
        SkyCoord([100, 100], [50, 150], unit="arcsec"), color="green", s=50
    )
    ax.text_coord(
        SkyCoord(50, 50, unit="arcsec"),
        "Plot Label",
        color="blue",
        ha="right",
        va="top",
    )
    return fig


def make_skycoord(*args, extra=None, **kwargs):
    return SkyCoord(*args, **kwargs)


class CelestialLowLevelWCS(BaseLowLevelWCS):
    """Minimal 2D celestial WCS with configurable SkyCoord keyword arguments."""

    def __init__(self, skycoord_kwargs, generator=None):
        self.skycoord_kwargs = skycoord_kwargs
        self.generator = generator

    pixel_n_dim = world_n_dim = 2
    world_axis_physical_types = ["pos.eq.ra", "pos.eq.dec"]
    world_axis_units = ["deg", "deg"]
    world_axis_object_components = [
        ("celestial", 0, "spherical.lon.degree"),
        ("celestial", 1, "spherical.lat.degree"),
    ]

    @property
    def world_axis_object_classes(self):
        if self.generator is None:
            return {"celestial": (SkyCoord, (), self.skycoord_kwargs)}
        else:
            return {"celestial": (SkyCoord, (), self.skycoord_kwargs, self.generator)}

    def pixel_to_world_values(self, *pixel_arrays):
        return pixel_arrays

    def world_to_pixel_values(self, *world_arrays):
        return world_arrays


@pytest.mark.parametrize(
    "skycoord_kwargs, expected",
    [
        ({}, ICRS()),
        ({"frame": "icrs"}, ICRS()),
        ({"frame": ICRS}, ICRS()),
        ({"frame": ICRS()}, ICRS()),
        ({"frame": "fk5", "equinox": "J2005", "unit": "deg"}, FK5(equinox="J2005")),
    ],
)
def test_wcsapi_to_celestial_frame(skycoord_kwargs, expected):
    frame = wcsapi_to_celestial_frame(CelestialLowLevelWCS(skycoord_kwargs))
    assert frame.is_equivalent_frame(expected)


def test_wcsapi_to_celestial_frame_generator():
    # Keyword arguments for a custom generator function may not all be valid
    # SkyCoord arguments, and should not prevent the frame from being parsed.
    wcs = CelestialLowLevelWCS(
        {"frame": "fk5", "equinox": "J2005", "unit": "deg", "extra": 1},
        generator=make_skycoord,
    )
    frame = wcsapi_to_celestial_frame(wcs)
    assert frame.is_equivalent_frame(FK5(equinox="J2005"))
    fig = Figure()
    ax = fig.add_subplot(projection=wcs)
    ax.scatter_coord(SkyCoord(1 * u.deg, 2 * u.deg, frame="galactic"))


def test_scatter_coord_frame_class():
    # Regression test for plot_coord/scatter_coord failing when the frame in
    # world_axis_object_classes is given as a class rather than an instance.
    fig = Figure()
    ax = fig.add_subplot(projection=CelestialLowLevelWCS({"frame": ICRS}))
    ax.scatter_coord(SkyCoord(1 * u.deg, 2 * u.deg, frame="galactic"))
