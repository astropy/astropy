# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""Check public cosmology constructor signatures with mypy."""

from typing import assert_type

from astropy.cosmology import FlatLambdaCDM, LambdaCDM


def test_constructor_signatures() -> None:
    assert_type(FlatLambdaCDM(H0=70, Om0=0.3), FlatLambdaCDM)
    assert_type(LambdaCDM(70, 0.3, Ode0=0.7, name="example"), LambdaCDM)
