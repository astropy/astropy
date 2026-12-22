# Licensed under a 3-clause BSD style license - see LICENSE.rst

import numpy as np
import pytest
from hypothesis import given
from hypothesis.extra.numpy import basic_indices
from numpy.testing import assert_equal

from astropy.utils.exceptions import AstropyDeprecationWarning
from astropy.utils.shapes import (
    ShapedLikeNDArray,
    check_broadcast,
    simplify_basic_index,
    unbroadcast,
)


class _ShapedDummy(ShapedLikeNDArray):
    def __init__(self, values):
        self._values = np.asarray(values)

    @property
    def shape(self):
        return self._values.shape

    def _apply(self, method, *args, **kwargs):
        if callable(method):
            values = method(self._values, *args, **kwargs)
        else:
            values = getattr(self._values, method)(*args, **kwargs)
        return self.__class__(values)


def test_check_broadcast_deprecation():
    with pytest.warns(AstropyDeprecationWarning):
        check_broadcast((1,), (2,))


@pytest.mark.filterwarnings("ignore")
def test_check_broadcast():
    assert check_broadcast((10, 1), (3,)) == (10, 3)
    assert check_broadcast((10, 1), (3,), (4, 1, 1, 3)) == (4, 1, 10, 3)
    with pytest.raises(ValueError):
        check_broadcast((10, 2), (3,))

    with pytest.raises(ValueError):
        check_broadcast((10, 1), (3,), (4, 1, 2, 3))


def test_unbroadcast():
    x = np.array([1, 2, 3])
    y = np.broadcast_to(x, (2, 4, 3))
    z = unbroadcast(y)
    assert z.shape == (3,)
    np.testing.assert_equal(z, x)

    x = np.ones((3, 5))
    y = np.broadcast_to(x, (5, 3, 5))
    z = unbroadcast(y)
    assert z.shape == (3, 5)


def test_repeat():
    shaped = _ShapedDummy([1, 2, 3])
    repeated = np.repeat(shaped, [3, 2, 3])
    assert isinstance(repeated, _ShapedDummy)
    assert_equal(repeated._values, [1, 1, 1, 2, 2, 3, 3, 3])
    assert_equal(np.repeat(shaped, 2)._values, [1, 1, 2, 2, 3, 3])

    shaped_2d = _ShapedDummy([[1, 2], [3, 4]])
    assert_equal(
        np.repeat(shaped_2d, 2, axis=0)._values, [[1, 2], [1, 2], [3, 4], [3, 4]]
    )
    assert_equal(
        np.repeat(shaped_2d, [1, 3], axis=1)._values, [[1, 2, 2, 2], [3, 4, 4, 4]]
    )


def test_take_out_raises():
    shaped = _ShapedDummy([1, 2, 3, 4])
    with pytest.raises(NotImplementedError, match="cannot pass 'out' argument"):
        shaped.take((0, 1), out=np.empty(2, dtype=int))


TEST_SHAPE = (13, 16, 4, 90)


@pytest.mark.parametrize(
    ("index", "expected"),
    [
        (slice(None), (slice(None), slice(0, 10, 1))),
        ((Ellipsis, -3), (slice(None), 7)),
        ((slice(2, -2), slice(-3, None)), (slice(2, -2), slice(7, 10, 1))),
        ((3, slice(None, None, 2)), (3, slice(0, 10, 2))),
    ],
)
def test_simplify_basic_index_unknown_size(index, expected):
    # If the size along a dimension is not known, the index for that dimension
    # should be returned unchanged.
    assert simplify_basic_index(index, shape=(None, 10)) == expected


@pytest.mark.parametrize("index", [-1, slice(-3, None), (slice(None), -1)])
def test_simplify_basic_index_unknown_size_negative(index):
    with pytest.raises(ValueError, match="since its size is not known"):
        simplify_basic_index(index, shape=(None, None))


class TestSimplifyBasicIndex:
    # We use a class here so that we can allocate the data once and for all to
    # speed up the testing.

    def setup_class(self):
        self.shape = TEST_SHAPE
        self.data = np.random.random(TEST_SHAPE)

    @given(basic_indices(TEST_SHAPE))
    def test_indexing(self, index):
        new_index = simplify_basic_index(index, shape=self.shape)
        assert_equal(self.data[index], self.data[new_index])
        assert isinstance(new_index, tuple)
        assert len(new_index) == len(self.shape)
        for idim, idx in enumerate(new_index):
            assert isinstance(idx, (slice, int))
            if isinstance(idx, int):
                assert idx >= 0
            else:
                assert isinstance(idx.start, int)
                assert idx.start >= 0
                assert idx.start < TEST_SHAPE[idim]
                if idx.stop is not None:
                    assert isinstance(idx.stop, int)
                    assert idx.stop >= 0
                    assert idx.stop <= TEST_SHAPE[idim]
                assert isinstance(idx.step, int)
