import pytest

from astropy import units as u
from astropy.units import imperial


def test_slug_matches_the_exact_definition():
    with u.add_enabled_units(imperial):
        # 1 lbf = 0.45359237 kg * 9.80665 m/s2 and 1 ft = 0.3048 m.
        assert u.imperial.slug.to(u.kg) == pytest.approx(14.593902937206364, rel=1e-14)


def test_lbf_and_derived_units_match_the_exact_definition():
    with u.add_enabled_units(imperial):
        assert u.imperial.lbf.to(u.N) == pytest.approx(4.4482216152605, rel=1e-14)
        assert u.imperial.kip.to(u.N) == pytest.approx(4448.2216152605, rel=1e-14)
        assert u.imperial.psi.to(u.Pa) == pytest.approx(6894.757293168361, rel=1e-14)


def test_horsepower_is_mechanical():
    with u.add_enabled_units(imperial):
        assert u.imperial.hp.to(u.W) == pytest.approx(745.6998715822702, rel=1e-14)
