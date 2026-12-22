# Licensed under a 3-clause BSD style license - see LICENSE.rst
import pytest

import astropy.units as u
from astropy.modeling.models import Gaussian1D, Linear1D
from astropy.utils.compat.optional_deps import HAS_ARRAY_API_STRICT

pytestmark = pytest.mark.skipif(
    not HAS_ARRAY_API_STRICT, reason="array_api_strict is not installed"
)

if HAS_ARRAY_API_STRICT:
    import array_api_strict as xp


def _values(array):
    return [float(v) for v in array]


def test_linear1d_preserves_array_api_float32():
    x = xp.asarray([-1.0, 0.0, 1.0], dtype=xp.float32)
    y = Linear1D(slope=2.0, intercept=-0.5)(x)
    assert hasattr(y, "__array_namespace__")
    assert y.dtype == xp.float32
    assert _values(y) == pytest.approx([-2.5, -0.5, 1.5], rel=1e-6)


def test_gaussian1d_preserves_array_api_dtype():
    x = xp.asarray([-1.0, 0.0, 1.0], dtype=xp.float64)
    y = Gaussian1D(amplitude=1.5, mean=0.25, stddev=0.8)(x)
    assert y.dtype == xp.float64
    expected = Gaussian1D(amplitude=1.5, mean=0.25, stddev=0.8)([-1.0, 0.0, 1.0])
    assert _values(y) == pytest.approx(list(expected), rel=1e-12)


def test_compound_model_preserves_array_api_float32():
    x = xp.asarray([-1.0, 0.0, 1.0], dtype=xp.float32)
    model = Linear1D(slope=2.0, intercept=-0.5) + Gaussian1D(
        amplitude=1.5, mean=0.25, stddev=0.8
    )
    y = model(x)
    assert y.dtype == xp.float32
    assert _values(y) == pytest.approx([-2.05746602, 0.9285172, 2.46658309], rel=1e-5)


def test_serial_compound_preserves_array_api():
    x = xp.asarray([0.0, 1.0], dtype=xp.float32)
    y = (
        Linear1D(slope=2.0, intercept=1.0)
        | Gaussian1D(amplitude=1.0, mean=3.0, stddev=1.0)
    )(x)
    assert y.dtype == xp.float32


def test_zero_dimensional_input_returns_zero_dimensional_array():
    x = xp.asarray(1.0, dtype=xp.float32)
    y = Linear1D(slope=2.0, intercept=-0.5)(x)
    assert y.shape == ()
    assert float(y) == pytest.approx(1.5, rel=1e-6)


def test_integer_input_promoted_to_default_real_float():
    x = xp.asarray([0, 1, 2], dtype=xp.int64)
    y = Linear1D(slope=2.0, intercept=-0.5)(x)
    real_dtype = xp.__array_namespace_info__().default_dtypes()["real floating"]
    assert y.dtype == real_dtype
    assert _values(y) == pytest.approx([-0.5, 1.5, 3.5])


def test_array_api_input_with_units_raises():
    model = Gaussian1D(amplitude=1.0 * u.m, mean=0.0, stddev=1.0)
    x = xp.asarray([0.0, 1.0], dtype=xp.float32)
    with pytest.raises(
        TypeError, match="Array API inputs are not supported for models with units"
    ):
        model(x)


def test_array_api_input_with_non_scalar_parameter_raises():
    model = Gaussian1D(amplitude=[1.0, 2.0], mean=0.0, stddev=1.0)
    x = xp.asarray([0.0, 1.0], dtype=xp.float32)
    with pytest.raises(
        TypeError, match="Array API inputs are not supported for non-scalar parameters"
    ):
        model(x)


def test_numpy_input_keeps_legacy_behavior():
    import numpy as np

    y = Linear1D(slope=2.0, intercept=-0.5)(np.array([0.0, 1.0], dtype=np.float32))
    assert isinstance(y, np.ndarray)
    assert y.dtype == np.float64
    assert list(y) == pytest.approx([-0.5, 1.5])
