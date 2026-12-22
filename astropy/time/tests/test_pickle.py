# Licensed under a 3-clause BSD style license - see LICENSE.rst

import pickle

import numpy as np
import pytest

from astropy.time import Time
from astropy.utils.masked import Masked


class TestPickle:
    """Basic pickle test of time"""

    def test_pickle(self):
        times = ["1999-01-01 00:00:00.123456789", "2010-01-01 00:00:00"]
        t1 = Time(times, scale="utc")

        for prot in range(pickle.HIGHEST_PROTOCOL):
            t1d = pickle.dumps(t1, prot)
            t1l = pickle.loads(t1d)
            assert np.all(t1l == t1)

        t2 = Time("2012-06-30 12:00:00", scale="utc")

        for prot in range(pickle.HIGHEST_PROTOCOL):
            t2d = pickle.dumps(t2, prot)
            t2l = pickle.loads(t2d)
            assert t2l == t2

    def test_cache_not_shared(self):
        t = Time(["2001:020", "2001:040", "2001:060", "2001:080"], out_subfmt="date")
        # Ensure something is in the cache.
        t.value
        assert "format" in t.cache
        td = pickle.dumps(t)
        assert "format" in t.cache
        tl = pickle.loads(td)
        assert "format" in t.cache
        assert "format" not in tl.cache
        t[0] = "1999:099"
        assert t.value[0] == "1999:099"
        assert tl.value[0] == "2001:020"

    @pytest.mark.parametrize("protocol", range(pickle.HIGHEST_PROTOCOL + 1))
    def test_pickle_masked(self, protocol):
        # Regression test for gh-20982: the mask was lost, and the unpickled
        # instance could not be replicated.
        t = Time(
            Masked(
                np.array([2461400.5, 2461401.5, 2461402.5]), mask=[False, True, False]
            ),
            format="jd",
        )
        tl = pickle.loads(pickle.dumps(t, protocol))
        assert tl.masked
        assert np.all(tl.mask == t.mask)
        assert np.all(tl.jd == t.jd)
        tr = tl.replicate(format="iso")
        assert np.all(tr.mask == t.mask)
        assert tr[0] == t[0]
        assert np.all(tl[1:].mask == t[1:].mask)
        # Scalar from an array without masked elements (also gh-20982).
        t0 = pickle.loads(pickle.dumps(t[0], protocol))
        assert t0.to_datetime() == t[0].to_datetime()

    @pytest.mark.parametrize("protocol", range(pickle.HIGHEST_PROTOCOL + 1))
    def test_pickle_masked_large(self, protocol):
        # numpy does not copy the data of a larger array on unpickling: the
        # array is then a view of the pickle bytes, not of another array.
        mask = np.zeros(300, dtype=bool)
        mask[1] = True
        t = Time(Masked(2461400.5 + np.arange(300.0), mask=mask), format="jd")
        tl = pickle.loads(pickle.dumps(t, protocol))
        assert np.all(tl.mask == t.mask)
        tr = tl.replicate(format="iso")
        assert np.all(tr.mask == t.mask)
        assert tr[0] == t[0]
        assert np.all(tl[1:].mask == t[1:].mask)
        assert np.all(tl.copy().mask == t.mask)

    @pytest.mark.parametrize("how", ["pickle", "copy"])
    def test_set_mask_after_pickle_or_copy(self, how):
        # jd1 and jd2 no longer share their mask after unpickling or copying,
        # so setting and clearing the mask has to change both.
        t = Time(
            Masked(
                np.array([2461400.5, 2461401.5, 2461402.5]), mask=[False, True, False]
            ),
            format="jd",
        )
        t2 = pickle.loads(pickle.dumps(t)) if how == "pickle" else t.copy()
        t2[1] = np.ma.nomask
        t2[0] = np.ma.masked
        expected = [True, False, False]
        assert np.all(t2.mask == expected)
        assert np.all(t2._time.jd1.mask == expected)
        assert np.all(t2._time.jd2.mask == expected)
        assert np.all(t2.jd.mask == expected)
        # The original is not affected.
        assert np.all(t.mask == [False, True, False])
