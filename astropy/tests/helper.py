# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
This module provides the tools used to internally run the astropy test suite
from the installed astropy.  It makes use of the |pytest| testing framework.
"""

import os
import pickle
import sys
import urllib.request

import pytest

from astropy.units import allclose as quantity_allclose  # noqa: F401

# For backward-compatibility with affiliated packages
from .runner import TestRunner  # noqa: F401

__all__ = [
    "assert_follows_unicode_guidelines",
    "assert_quantity_allclose",
    "check_pickling_recovery",
    "generic_recursive_equality_test",
    "pickle_protocol",
    "require_subprocess",
    "skip_if_all_sesame_down",
    "skip_if_any_sesame_down",
]


# https://docs.github.com/en/actions/learn-github-actions/variables#default-environment-variables
CI = os.environ.get("CI", "false") == "true"
IS_CRON = os.environ.get("IS_CRON", "false") == "true"

require_subprocess = pytest.mark.skipif(
    sys.platform in {"android", "emscripten", "ios", "wasi"},
    reason=f"subprocesses are not supported on {sys.platform=!r}",
)


def assert_follows_unicode_guidelines(x, roundtrip=None):
    """
    Test that an object follows our Unicode policy.  See
    "Unicode guidelines" in the coding guidelines.

    Parameters
    ----------
    x : object
        The instance to test

    roundtrip : module, optional
        When provided, this namespace will be used to evaluate
        ``repr(x)`` and ensure that it roundtrips.  It will also
        ensure that ``__bytes__(x)`` roundtrip.
        If not provided, no roundtrip testing will be performed.
    """
    from astropy import conf

    with conf.set_temp("unicode_output", False):
        assert format(x, "").isascii()
        str_x = str(x)
        assert str_x.isascii()
        repr_x = repr(x)
        assert repr_x.isascii()
        if roundtrip is not None:
            assert type(x)(str_x) == x
            assert eval(repr_x, roundtrip) == x

    with conf.set_temp("unicode_output", True):
        assert repr(x) == repr_x
        if roundtrip is not None:
            assert type(x)(str(x)) == x


@pytest.fixture(params=[0, 1, 4, -1])
def pickle_protocol(request):
    """
    Fixture to run all the tests for protocols 0, 1, 4 and -1 (most advanced).

    * 0 is the original "human-readable" protocol
    * 1 is the oldest binary format
    * 4 introduced in Python 3.4, has been the default in 3.8-3.13
    * -1 is the most advanced, which is 5 since Python 3.8, default from 3.14,
      and the first binary format to preserve byteorder.

    (Originally from astropy.table.tests.test_pickle).
    """
    return request.param


def generic_recursive_equality_test(a, b, class_history):
    """
    Check if the attributes of a and b are equal. Then,
    check if the attributes of the attributes are equal.
    """
    # NOTE: The call may need to be adapted if other objects implementing a __getstate__
    # with required argument(s) are passed to this function.
    # For a class with `__slots__` the default state is not a `dict`;
    # with neither `__dict__` nor `__slots__` it is `None`.
    state = a.__getstate__(a) if isinstance(a, type) else a.__getstate__()
    dict_a = state if isinstance(state, dict) else getattr(a, "__dict__", {})
    dict_b = b.__dict__
    for key in dict_a:
        assert key in dict_b, f"Did not pickle {key}"

        if dict_a[key].__class__.__eq__ is not object.__eq__:
            # Only compare if the class defines a proper equality test.
            # E.g., info does not define __eq__, and hence defers to
            # object.__eq__, which is equivalent to checking that two
            # instances are the same.  This will generally not be true
            # after pickling.
            eq = dict_a[key] == dict_b[key]
            if "__iter__" in dir(eq):
                eq = False not in eq
            assert eq, f"Value of {key} changed by pickling"

        if hasattr(dict_a[key], "__dict__"):
            if dict_a[key].__class__ in class_history:
                # attempt to prevent infinite recursion
                pass
            else:
                new_class_history = [dict_a[key].__class__]
                new_class_history.extend(class_history)
                generic_recursive_equality_test(
                    dict_a[key], dict_b[key], new_class_history
                )


def check_pickling_recovery(original, protocol):
    """
    Try to pickle an object. If successful, make sure
    the object's attributes survived pickling and unpickling.
    """
    f = pickle.dumps(original, protocol=protocol)
    unpickled = pickle.loads(f)
    class_history = [original.__class__]
    generic_recursive_equality_test(original, unpickled, class_history)


def assert_quantity_allclose(actual, desired, rtol=1.0e-7, atol=None, **kwargs):
    """
    Raise an assertion if two objects are not equal up to desired tolerance.

    This is a :class:`~astropy.units.Quantity`-aware version of
    :func:`numpy.testing.assert_allclose`.
    """
    import numpy as np

    from astropy.units.quantity import _unquantify_allclose_arguments

    __tracebackhide__ = True
    np.testing.assert_allclose(
        *_unquantify_allclose_arguments(actual, desired, rtol, atol), **kwargs
    )


def skip_if_all_sesame_down():
    """Skip the current test unless at least one Sesame mirror responds."""
    # Local import to avoid potential circular import problems.
    from astropy.coordinates.name_resolve import sesame_url
    from astropy.utils.data import conf

    for url in sesame_url.get():
        try:
            with urllib.request.urlopen(url, timeout=conf.remote_timeout) as response:
                if response.getcode() == 200:
                    return
        except OSError:
            # URLError, HTTPError, and TimeoutError are all OSError subclasses
            continue
    pytest.skip("All Sesame mirrors appear to be down")


def skip_if_any_sesame_down():
    """Skip the current test unless all Sesame mirrors respond."""
    # Local import to avoid potential circular import problems.
    from astropy.coordinates.name_resolve import sesame_url
    from astropy.utils.data import conf

    for url in sesame_url.get():
        try:
            with urllib.request.urlopen(url, timeout=conf.remote_timeout) as response:
                if response.getcode() != 200:
                    pytest.skip("A Sesame mirror appear to be down")
        except OSError:
            # URLError, HTTPError, and TimeoutError are all OSError subclasses
            pytest.skip("A Sesame mirror appear to be down")


_skip_docstring_tests_with_optimized_python = pytest.mark.skipif(
    sys.flags.optimize >= 2, reason="docstrings are not testable in optimized mode"
)
