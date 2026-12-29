# Licensed under a 3-clause BSD style license - see LICENSE.rst

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_equal

from astropy.stats.jackknife import jackknife_resampling, jackknife_stats
from astropy.utils.compat.optional_deps import HAS_SCIPY
from astropy.utils.masked import Masked


def test_jackknife_resampling():
    data = np.array([1, 2, 3, 4])
    answer = np.array([[2, 3, 4], [1, 3, 4], [1, 2, 4], [1, 2, 3]])
    assert_equal(answer, jackknife_resampling(data))


# test jackknife stats, except confidence interval
@pytest.mark.skipif(not HAS_SCIPY, reason="requires scipy")
def test_jackknife_stats():
    # Test from the third example of Ref.[3]
    data = np.array((115, 170, 142, 138, 280, 470, 480, 141, 390))
    # true estimate, bias, and std_err
    answer = (258.4444, 0.0, 50.25936)
    assert_allclose(answer, jackknife_stats(data, np.mean)[0:3], atol=1e-4)


# test jackknife stats, including confidence intervals
@pytest.mark.skipif(not HAS_SCIPY, reason="requires scipy")
def test_jackknife_stats_conf_interval():
    # Test from the first example of Ref.[3]

    # fmt: off
    data = np.array(
        [
            48, 42, 36, 33, 20, 16, 29, 39, 42, 38, 42, 36, 20, 15,
            42, 33, 22, 20, 41, 43, 45, 34, 14, 22, 6, 7, 0, 15, 33,
            34, 28, 29, 34, 41, 4, 13, 32, 38, 24, 25, 47, 27, 41, 41,
            24, 28, 26, 14, 30, 28, 41, 40
        ]
    )
    # fmt: on

    data = np.reshape(data, (-1, 2))
    data = data[:, 1]

    # true estimate, bias, and std_err
    answer = (113.7862, -4.376391, 22.26572)

    # calculate the mle of the variance (biased estimator!)
    def mle_var(x):
        return np.sum((x - np.mean(x)) * (x - np.mean(x))) / len(x)

    assert_allclose(answer, jackknife_stats(data, mle_var, 0.95)[0:3], atol=1e-4)

    # test confidence interval
    answer = np.array((70.14615, 157.42616))
    assert_allclose(answer, jackknife_stats(data, mle_var, 0.95)[3], atol=1e-4)


def test_jackknife_stats_exceptions():
    with pytest.raises(ValueError):
        jackknife_stats(np.arange(2), np.mean, confidence_level=42)


def test_jackknife_resampling_masked_array():
    data = np.ma.array([1, 2, 3, 4, 999], mask=[0, 0, 0, 0, 1])
    expected = jackknife_resampling(np.array([1, 2, 3, 4]))
    assert_equal(expected, jackknife_resampling(data))


def test_jackknife_resampling_masked_array_no_masked_entries():
    data = np.ma.array([1, 2, 3])
    expected = jackknife_resampling(np.array([1, 2, 3]))
    assert_equal(expected, jackknife_resampling(data))


@pytest.mark.skipif(not HAS_SCIPY, reason="requires scipy")
def test_jackknife_stats_masked_array():
    data = np.ma.array([1.0, 2.0, 3.0, 4.0, 1000.0], mask=[0, 0, 0, 0, 1])
    est, bias, se, ci = jackknife_stats(data, np.mean)
    expected_est, expected_bias, expected_se, expected_ci = jackknife_stats(
        data.compressed(), np.mean
    )
    assert_allclose(est, expected_est)
    assert_allclose(bias, expected_bias)
    assert_allclose(se, expected_se)
    assert_allclose(ci, expected_ci)


@pytest.mark.skipif(not HAS_SCIPY, reason="requires scipy")
def test_jackknife_stats_masked_first_and_last():
    for data in (
        np.ma.array([1000.0, 1.0, 2.0, 3.0], mask=[1, 0, 0, 0]),
        np.ma.array([1.0, 2.0, 3.0, 1000.0], mask=[0, 0, 0, 1]),
    ):
        est, bias, se, ci = jackknife_stats(data, np.std)
        expected = jackknife_stats(data.compressed(), np.std, 0.95)
        for res, exp in zip((est, bias, se, ci), expected):
            assert_allclose(res, exp)


@pytest.mark.skipif(not HAS_SCIPY, reason="requires scipy")
def test_jackknife_stats_masked_multiple_entries():
    data = np.ma.array([1.0, 500.0, 2.0, 3.0, 900.0, 4.0], mask=[0, 1, 0, 0, 1, 0])
    expected = jackknife_stats(data.compressed(), np.mean, 0.95)
    result = jackknife_stats(data, np.mean)
    for res, exp in zip(result, expected):
        assert_allclose(res, exp)


@pytest.mark.skipif(not HAS_SCIPY, reason="requires scipy")
def test_jackknife_stats_masked_vector_statistic():
    data = np.ma.array([1.0, 2.0, 3.0, 4.0, 1000.0], mask=[0, 0, 0, 0, 1])

    def mean_and_std(x):
        return np.array([np.mean(x), np.std(x)])

    result = jackknife_stats(data, mean_and_std)
    expected = jackknife_stats(data.compressed(), mean_and_std)
    for res, exp in zip(result, expected):
        assert_allclose(res, exp)


def test_jackknife_masked_all_masked_raises():
    data = np.ma.array([1.0, 2.0], mask=[1, 1])
    with pytest.raises(ValueError, match="data must contain at least one measurement"):
        jackknife_resampling(data)
    with pytest.raises(ValueError, match="data must contain at least one measurement"):
        jackknife_stats(data, np.mean)


def test_jackknife_resampling_astropy_masked():
    data = Masked(np.array([1.0, 2.0, 3.0, 4.0, 999.0]), mask=[0, 0, 0, 0, 1])
    expected = jackknife_resampling(np.array([1.0, 2.0, 3.0, 4.0]))
    assert_equal(expected, jackknife_resampling(data))


@pytest.mark.skipif(not HAS_SCIPY, reason="requires scipy")
def test_jackknife_stats_astropy_masked():
    values = np.array([1.0, 2.0, 3.0, 4.0, 1000.0])
    data = Masked(values, mask=[0, 0, 0, 0, 1])
    result = jackknife_stats(data, np.mean)
    expected = jackknife_stats(values[:4], np.mean)
    for res, exp in zip(result, expected):
        assert_allclose(res, exp)
