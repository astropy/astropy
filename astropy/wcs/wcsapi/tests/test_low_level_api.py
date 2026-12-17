import pytest

from astropy.wcs.wcsapi.low_level_api import validate_physical_types


def test_validate_physical_types():
    # Check valid cases
    validate_physical_types(["pos.eq.ra", "pos.eq.ra"])
    validate_physical_types(["spect.dopplerVeloc.radio", "custom:spam"])
    validate_physical_types(["time", None])
    validate_physical_types(["em.wl;obs.atmos", "phot.flux;em.radio;arith.ratio"])

    # Make sure validation is case sensitive
    with pytest.raises(
        ValueError, match=r"'Pos\.eq\.dec' is not a valid IOVA UCD1\+ physical type"
    ):
        validate_physical_types(["pos.eq.ra", "Pos.eq.dec"])

    # Make sure nonsense types are picked up
    with pytest.raises(
        ValueError, match=r"'spam' is not a valid IOVA UCD1\+ physical type"
    ):
        validate_physical_types(["spam"])


@pytest.mark.parametrize(
    "physical_type",
    [
        "",
        "em.wl;spam",
        "spam;obs.atmos",
        "em.wl;",
        ";obs.atmos",
        "em.wl;;obs.atmos",
        "em.wl; obs.atmos",
        "em.wl;Obs.atmos",
    ],
)
def test_validate_physical_types_invalid_compound(physical_type):
    with pytest.raises(
        ValueError, match=r"is not a valid IOVA UCD1\+ physical type"
    ):
        validate_physical_types([physical_type])