# Licensed under a 3-clause BSD style license - see LICENSE.rst

import pickle

import numpy as np
import pytest

import astropy.units as u
from astropy.coordinates import Angle, Latitude, Longitude
from astropy.units import Quantity
from astropy.utils.masked import Masked


@pytest.mark.parametrize(
    "data",
    [
        Quantity([1, 2, 3], u.m),
        Angle([1, 2, 3], u.deg),
        Latitude([1, 2, 3], u.deg),
        Longitude([1, 2, 3], u.deg),
    ],
)
def test_masked_pickle(data):
    mask = [True, False, False]
    m = Masked(data, mask=mask)

    # Force creation of the info object (see #19142)
    assert m.info is not None

    m2 = pickle.loads(pickle.dumps(m))

    np.testing.assert_array_equal(m.unmasked, m2.unmasked)
    np.testing.assert_array_equal(m.mask, m2.mask)

    assert m.unit == m2.unit
    assert type(m) is type(m2)
    assert type(m.info) is type(m2.info)


@pytest.mark.parametrize(
    "data",
    [
        np.array([1.0, 2.0, 3.0]),
        np.rec.fromarrays([[1, 2, 3], [4.0, 5.0, 6.0]], names="a,b"),
    ],
)
def test_masked_ndarray_pickle(data):
    # Regression test for gh-19154: the mask was dropped on pickling.
    mask = [True, False, False]
    if data.dtype.names:
        mask = np.array(
            [(m, not m) for m in mask], dtype=np.ma.make_mask_descr(data.dtype)
        )
    m = Masked(data, mask=mask)
    m2 = pickle.loads(pickle.dumps(m))

    assert type(m2) is type(m)
    np.testing.assert_array_equal(m2.unmasked, m.unmasked)
    np.testing.assert_array_equal(m2.mask, m.mask)


def test_masked_ndarray_unpickle_old_format():
    # Pickles made before gh-19154 was fixed hold only the ndarray state.
    # The mask is lost, but the result should still be a usable instance.
    m = Masked(np.array([1.0, 2.0, 3.0]), mask=[True, False, False])
    func, args, state = np.ndarray.__reduce__(m)
    m2 = func(*args)
    m2.__setstate__(state)

    assert type(m2) is type(m)
    np.testing.assert_array_equal(m2.unmasked, m.unmasked)
    np.testing.assert_array_equal(m2.mask, [False, False, False])
    np.testing.assert_array_equal(m2[1:].unmasked, [2.0, 3.0])
