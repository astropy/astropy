# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""Tests for Python Array API interoperability in astropy.modeling."""

import numpy as np
import pytest
from numpy.testing import assert_allclose

from astropy import units as u
from astropy.modeling.models import Gaussian1D, Linear1D, Planar2D
from astropy.modeling.utils import _get_array_namespace
from astropy.utils.compat.optional_deps import HAS_ARRAY_API_STRICT
from astropy.utils.masked import Masked


def test_numpy_fast_path_and_behavior():
    """NumPy arrays, scalars, Quantity, and Masked stay on the NumPy path."""
    lin = Linear1D(slope=2.5, intercept=-1.0)
    gau = Gaussian1D(amplitude=3.0, mean=0.5, stddev=1.2)

    assert _get_array_namespace(np.array([1.0, 2.0])) is None
    assert _get_array_namespace(np.float64(1.0)) is None
    assert _get_array_namespace(1.0 * u.m) is None
    assert (
        _get_array_namespace(Masked(np.array([1.0, 2.0]), mask=[False, True])) is None
    )

    # 0-D NumPy scalar input still returns a Python scalar
    assert isinstance(lin(1.5), float)
    assert isinstance(gau(np.float64(0.5)), float)

    # NumPy float32 input retains legacy float64 coercion behavior
    x32 = np.array([0.0, 1.0, 2.0], dtype=np.float32)
    assert lin(x32).dtype == np.float64
    assert gau(x32).dtype == np.float64


@pytest.mark.skipif(not HAS_ARRAY_API_STRICT, reason="requires array_api_strict")
class TestArrayAPIStrict:
    @pytest.mark.parametrize("dtype_name", ["float32", "float64"])
    @pytest.mark.parametrize(
        "data",
        [
            0.75,
            [-2.0, -0.5, 0.5, 2.0],
            [[-1.0, 0.0, 1.0], [2.0, 3.0, 4.0]],
        ],
        ids=["0d", "1d", "2d"],
    )
    @pytest.mark.parametrize(
        "model",
        [
            Linear1D(slope=2.5, intercept=-1.0),
            Gaussian1D(amplitude=3.0, mean=0.5, stddev=1.2),
        ],
        ids=["Linear1D", "Gaussian1D"],
    )
    def test_single_models_preserve_backend_dtype_and_shape(
        self, model, data, dtype_name
    ):
        import array_api_strict as xp

        dtype = getattr(xp, dtype_name)
        x = xp.asarray(data, dtype=dtype)
        y = model(x)

        assert type(y) is type(x)
        assert y.dtype == x.dtype
        assert y.shape == x.shape

        expected = model(np.asarray(data, dtype=np.float64))
        rtol = 1e-5 if dtype_name == "float32" else 1e-12
        assert_allclose(np.asarray(y), expected, rtol=rtol)

    @pytest.mark.parametrize("dtype_name", ["float32", "float64"])
    @pytest.mark.parametrize(
        "data",
        [0.5, [-1.0, 0.0, 1.0, 2.0], [[-1.0, 0.5], [1.5, 2.5]]],
        ids=["0d", "1d", "2d"],
    )
    def test_compound_models_arithmetic_and_serial(self, data, dtype_name):
        import array_api_strict as xp

        dtype = getattr(xp, dtype_name)
        x = xp.asarray(data, dtype=dtype)
        x_np = np.asarray(data, dtype=np.float64)

        lin = Linear1D(slope=2.0, intercept=-0.5)
        gau = Gaussian1D(amplitude=1.5, mean=0.25, stddev=0.8)

        rtol = 1e-5 if dtype_name == "float32" else 1e-12
        for compound in (lin + gau, lin - gau, lin * gau, lin | gau):
            y = compound(x)
            assert type(y) is type(x)
            assert y.dtype == x.dtype
            assert y.shape == x.shape
            assert_allclose(np.asarray(y), compound(x_np), rtol=rtol)

    @pytest.mark.parametrize("dtype_name", ["int32", "int64"])
    def test_integer_array_api_inputs_cast_to_default_float(self, dtype_name):
        import array_api_strict as xp

        dtype = getattr(xp, dtype_name)
        default_float = xp.__array_namespace_info__().default_dtypes()["real floating"]

        x = xp.asarray([-1, 0, 1, 2], dtype=dtype)
        x_np = np.asarray([-1, 0, 1, 2], dtype=np.float64)

        for model in (
            Linear1D(slope=2.0, intercept=1.0),
            Gaussian1D(amplitude=2.0, mean=0.5, stddev=1.0),
        ):
            y = model(x)
            assert type(y) is type(x)
            assert y.dtype == default_float
            assert y.shape == x.shape
            assert_allclose(np.asarray(y), model(x_np))

    def test_mixed_namespaces_raise_type_error(self):
        import array_api_strict as xp

        x_strict = xp.asarray([1.0, 2.0], dtype=xp.float64)
        y_np = np.array([3.0, 4.0], dtype=np.float64)

        with pytest.raises(TypeError, match="Mixed array namespaces"):
            _get_array_namespace(x_strict, y_np)

        model_2d = Planar2D(slope_x=1.0, slope_y=2.0, intercept=0.5)
        with pytest.raises(TypeError, match="Mixed array namespaces"):
            model_2d(x_strict, y_np)

    def test_unsupported_units_and_model_sets_raise_type_error(self):
        import array_api_strict as xp

        x = xp.asarray([1.0, 2.0], dtype=xp.float64)

        model_with_units = Gaussian1D(
            amplitude=1.0 * u.Jy, mean=0.5 * u.m, stddev=1.0 * u.m
        )
        with pytest.raises(TypeError, match="models with units"):
            model_with_units(x)

        model_set = Linear1D(slope=[1.0, 2.0], intercept=[0.0, 1.0], n_models=2)
        with pytest.raises(TypeError, match="model sets"):
            model_set(x, model_set_axis=False)
