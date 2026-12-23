# Licensed under a 3-clause BSD style license - see LICENSE.rst

"""Functions for serializing astropy objects to YAML.

It provides functions `~astropy.io.misc.yaml.dump`,
`~astropy.io.misc.yaml.load`, and `~astropy.io.misc.yaml.load_all` which
call the corresponding functions in `PyYaml <https://pyyaml.org>`_ but use the
`~astropy.io.misc.yaml.AstropyDumper` and `~astropy.io.misc.yaml.AstropyLoader`
classes to define custom YAML tags for the following astropy classes:
- `astropy.units.Unit`
- `astropy.units.Quantity`
- `astropy.time.Time`
- `astropy.time.TimeDelta`
- `astropy.coordinates.SkyCoord`
- `astropy.coordinates.Angle`
- `astropy.coordinates.Latitude`
- `astropy.coordinates.Longitude`
- `astropy.coordinates.EarthLocation`
- `astropy.table.SerializedColumn`

Examples
--------
    >>> from astropy.io.misc import yaml
    >>> import astropy.units as u
    >>> from astropy.time import Time
    >>> from astropy.coordinates import EarthLocation
    >>> t = Time(2457389.0, format='mjd',
    ...          location=EarthLocation(1000, 2000, 3000, unit=u.km))
    >>> td = yaml.dump(t)
    >>> print(td)
    !astropy.time.Time
    format: mjd
    in_subfmt: '*'
    jd1: 4857390.0
    jd2: -0.5
    location: !astropy.coordinates.earth.EarthLocation
    ellipsoid: WGS84
    x: !astropy.units.Quantity
        unit: &id001 !astropy.units.Unit {unit: km}
        value: 1000.0
    y: !astropy.units.Quantity
        unit: *id001
        value: 2000.0
    z: !astropy.units.Quantity
        unit: *id001
        value: 3000.0
    out_subfmt: '*'
    precision: 3
    scale: utc
    >>> ty = yaml.load(td)
    >>> ty
    <Time object: scale='utc' format='mjd' value=2457389.0>
    >>> ty.location  # doctest: +FLOAT_CMP
    <EarthLocation (1000., 2000., 3000.) km>
"""

import base64
import itertools
import math
import operator
from collections.abc import Iterable
from collections.abc import Set as AbstractSet
from typing import Any, SupportsIndex

import numpy as np
import yaml

from astropy import coordinates as coords
from astropy import units as u
from astropy.table import SerializedColumn
from astropy.time import Time, TimeDelta

__all__ = ["AstropyDumper", "AstropyLoader", "dump", "load", "load_all"]


def _unit_representer(dumper, obj):
    out = {"unit": str(obj.to_string())}
    return dumper.represent_mapping("!astropy.units.Unit", out)


def _unit_constructor(loader, node):
    map = loader.construct_mapping(node)
    return u.Unit(map["unit"], parse_strict="warn")


def _serialized_column_representer(dumper, obj):
    return dumper.represent_mapping("!astropy.table.SerializedColumn", obj)


def _serialized_column_constructor(loader, node):
    map = loader.construct_mapping(node)
    return SerializedColumn(map)


def _time_representer(dumper, obj):
    out = obj.info._represent_as_dict()
    return dumper.represent_mapping("!astropy.time.Time", out)


def _time_constructor(loader, node):
    map = loader.construct_mapping(node)
    return Time.info._construct_from_dict(map)


def _timedelta_representer(dumper, obj):
    out = obj.info._represent_as_dict()
    return dumper.represent_mapping("!astropy.time.TimeDelta", out)


def _timedelta_constructor(loader, node):
    map = loader.construct_mapping(node)
    return TimeDelta.info._construct_from_dict(map)


def _dtype_from_yaml(dtype):
    """Return numpy dtype from a YAML ``dtype`` value, refusing object dtypes.

    The dtype and buffer of a numpy array in YAML come straight from the file, which may
    be untrusted. For an object dtype the buffer would be interpreted as ``PyObject``
    pointers that get dereferenced on access, so such arrays must never be constructed.
    Using ``hasobject`` on the resolved dtype catches every spelling (``object``, ``O``)
    as well as object fields nested in a structured dtype.
    """
    dtype = np.dtype(dtype)
    if dtype.hasobject:
        raise TypeError(f"cannot load numpy array with object dtype {dtype}")
    return dtype


def _ndarray_representer(dumper, obj):
    if obj.dtype.hasobject:
        raise TypeError(f"cannot serialize numpy object array: {obj}")

    if obj.flags.c_contiguous:
        order = "C"
    elif obj.flags.f_contiguous:
        order = "F"
        obj = obj.T
    else:
        order = "C"
        obj = np.ascontiguousarray(obj)

    data_b64 = base64.b64encode(obj.tobytes())

    out = {
        "buffer": data_b64,
        "dtype": str(obj.dtype) if not obj.dtype.fields else obj.dtype.descr,
        "shape": obj.shape,
        "order": order,
    }

    return dumper.represent_mapping("!numpy.ndarray", out)


# Keywords of ``np.ndarray`` that a ``!numpy.ndarray`` or ``!numpy.void`` YAML node may
# supply. The representers write only ``buffer``, ``dtype``, ``shape`` and ``order``;
# ``offset`` and ``strides`` are accepted for hand-written YAML but are bounds-checked.
_NDARRAY_YAML_KEYS = frozenset(
    {"buffer", "dtype", "shape", "order", "offset", "strides"}
)
_VOID_YAML_KEYS = frozenset({"buffer", "dtype", "offset"})


def _check_buffer_extent(
    buffer: bytes,
    dtype: np.dtype,
    shape: SupportsIndex | Iterable[SupportsIndex],
    *,
    offset: SupportsIndex = 0,
    strides: Iterable[SupportsIndex] | None = None,
    order: str | None = None,
) -> None:
    """Check that the array described by these ``np.ndarray`` arguments fits in ``buffer``.

    The buffer, offset and strides of a numpy array in YAML come from the file, so they
    are validated here rather than left to numpy, whose checks are incomplete. numpy does
    not refuse a negative ``offset`` when no ``strides`` are given, and it does its bounds
    arithmetic in C integers that wrap around, so a huge ``offset`` or a set of huge
    ``strides`` whose extent sums to a multiple of 2**64 passes its check. Here all
    arithmetic is on Python integers, so huge values cannot overflow.

    The array also may not hold more data than the buffer, so that a stride of 0 cannot
    make a few bytes of YAML describe an arbitrarily large array. For the same reason a
    dtype with an item size of zero is refused unless the array is empty. The arrays
    that astropy writes are contiguous, so they always pass, with the one exception of
    a non-empty array of dtype ``V0``.

    The parameters mirror those of ``np.ndarray``, so that the keyword arguments for
    it can be passed in unchanged.

    Parameters
    ----------
    buffer : bytes
        Decoded data buffer the array is a view of.
    dtype : numpy.dtype
        Data type of the array. Only its ``itemsize`` is used.
    shape : int or iterable of int
        Shape of the array. Any object accepted by `operator.index` counts as an
        integer, so a float or a string is refused.
    offset : int, optional
        Offset in bytes of the first element from the start of ``buffer``.
    strides : iterable of int or None, optional
        Strides in bytes, one per dimension of ``shape``. If `None`, the array is
        contiguous.
    order : str or None, optional
        Memory layout, ``'C'`` or ``'F'``. Accepted so that all ``np.ndarray``
        keyword arguments can be passed, but not used: a contiguous array spans
        the same bytes in either order.

    Raises
    ------
    TypeError
        If ``shape``, ``offset`` or ``strides`` contain a value that is not an integer.
    ValueError
        If ``shape`` has a negative dimension, ``offset`` is negative, ``strides``
        has a different length from ``shape``, ``dtype`` has an item size of zero
        and the array is not empty, the array holds more bytes than ``buffer``, or
        any element of the array would lie outside ``buffer``.
    """
    # Ensure offset is really an integer and turn it into a Python int
    offset = operator.index(offset)
    shape = tuple(map(operator.index, shape if np.iterable(shape) else (shape,)))
    if any(n < 0 for n in shape):
        raise ValueError(f"negative dimensions in numpy array shape {shape}")
    if offset < 0:
        raise ValueError(f"numpy array offset {offset} must not be negative")

    nbytes = len(buffer)
    if 0 in shape:
        # An empty array touches no memory, but the offset should still be sane.
        if offset > nbytes:
            raise ValueError(
                f"numpy array offset {offset} is beyond the buffer of {nbytes} bytes"
            )
        return

    if dtype.itemsize == 0:
        # The elements of such an array (e.g. dtype ``S0`` or ``V0``) take no space, so
        # no buffer size could limit how many of them the shape describes.
        raise ValueError(
            f"numpy array with shape {shape} has dtype {dtype!r} with an item size "
            "of zero, which is only allowed for an empty array"
        )

    size_bytes = math.prod(shape) * dtype.itemsize
    if size_bytes > nbytes:
        raise ValueError(
            f"numpy array with shape {shape} and dtype {dtype} holds {size_bytes} "
            f"bytes, more than its buffer of {nbytes} bytes"
        )

    if strides is None:
        # Contiguous in C or Fortran order: either way it spans size * itemsize bytes.
        low = offset
        high = offset + size_bytes
    else:
        strides = tuple(map(operator.index, strides))
        if len(strides) != len(shape):
            raise ValueError(
                f"numpy array strides {strides} do not match its shape {shape}"
            )
        # Same calculation numpy does in C (get_array_memory_extents).
        spans = [(n - 1) * stride for n, stride in zip(shape, strides)]
        low = offset + sum(span for span in spans if span < 0)
        high = offset + sum(span for span in spans if span > 0) + dtype.itemsize

    if low < 0 or high > nbytes:
        raise ValueError(
            f"numpy array with shape {shape}, offset {offset} and strides {strides} "
            f"does not fit in its buffer of {nbytes} bytes"
        )


def _ndarray_kwargs_from_yaml(
    loader: yaml.SafeLoader,
    node: yaml.MappingNode,
    allowed_keys: AbstractSet[str],
    **fixed: Any,
) -> dict[str, Any]:
    """Return validated ``np.ndarray`` keyword arguments from a YAML mapping node.

    This is shared by the ``!numpy.ndarray`` and ``!numpy.void`` constructors. The
    buffer is decoded from base64, the dtype is built by `_dtype_from_yaml` (which
    refuses object dtypes), and the extent of the array is checked against the buffer
    by `_check_buffer_extent`.

    Parameters
    ----------
    loader : yaml.SafeLoader
        Loader that is constructing the document, normally an `AstropyLoader`.
    node : yaml.MappingNode
        Mapping node of the ``!numpy.ndarray`` or ``!numpy.void`` tag.
    allowed_keys : set of str
        Keys the node may contain. They must all be ``np.ndarray`` arguments.
    **fixed : Any
        ``np.ndarray`` arguments set by the constructor rather than the YAML, such as
        ``shape=()`` for a void. They override any value in the node.

    Returns
    -------
    dict
        Keyword arguments for ``np.ndarray``, with ``buffer`` as bytes and ``dtype``
        as a `numpy.dtype`.

    Raises
    ------
    TypeError
        If the node has a key not in ``allowed_keys``, its dtype is an object dtype,
        or a shape, offset or stride is not an integer.
    ValueError
        If the array would not lie entirely within the buffer.
    """
    # Need deep=True since for structured dtype, the contents include lists and
    # tuples, which need recursion via construct_sequence.
    kwargs = loader.construct_mapping(node, deep=True)
    if unknown := kwargs.keys() - allowed_keys:
        raise TypeError(
            f"unexpected key(s) {sorted(map(str, unknown))} for {node.tag} in YAML; "
            f"allowed keys are {sorted(allowed_keys)}"
        )
    kwargs.update(fixed)
    kwargs["buffer"] = base64.b64decode(kwargs["buffer"])
    kwargs["dtype"] = _dtype_from_yaml(kwargs["dtype"])
    _check_buffer_extent(**kwargs)
    return kwargs


def _ndarray_constructor(loader, node):
    kwargs = _ndarray_kwargs_from_yaml(loader, node, _NDARRAY_YAML_KEYS)
    return np.ndarray(**kwargs)


def _void_representer(dumper, obj):
    if obj.dtype.hasobject:
        raise TypeError(f"cannot serialize numpy object array: {obj}")

    data_b64 = base64.b64encode(obj.tobytes())
    out = {
        "buffer": data_b64,
        "dtype": str(obj.dtype) if not obj.dtype.fields else obj.dtype.descr,
    }
    return dumper.represent_mapping("!numpy.void", out)


def _void_constructor(loader, node):
    # Interpret as node as an array scalar and then index to change to void.
    kwargs = _ndarray_kwargs_from_yaml(loader, node, _VOID_YAML_KEYS, shape=())
    return np.ndarray(**kwargs)[()]


def _quantity_representer(tag):
    def representer(dumper, obj):
        out = obj.info._represent_as_dict()
        return dumper.represent_mapping(tag, out)

    return representer


def _quantity_constructor(cls):
    def constructor(loader, node):
        map = loader.construct_mapping(node)
        return cls.info._construct_from_dict(map)

    return constructor


def _skycoord_representer(dumper, obj):
    map = obj.info._represent_as_dict()
    return dumper.represent_mapping("!astropy.coordinates.sky_coordinate.SkyCoord", map)


def _skycoord_constructor(loader, node):
    map = loader.construct_mapping(node)
    return coords.SkyCoord.info._construct_from_dict(map)


# Straight from yaml's Representer
def _complex_representer(self, data):
    if data.imag == 0.0:
        data = f"{data.real!s}"
    elif data.real == 0.0:
        data = f"{data.imag!s}j"
    elif data.imag > 0:
        data = f"{data.real!s}+{data.imag!s}j"
    else:
        data = f"{data.real!s}{data.imag!s}j"
    return self.represent_scalar("tag:yaml.org,2002:python/complex", data)


def _complex_constructor(loader, node):
    map = loader.construct_scalar(node)
    return complex(map)


class AstropyLoader(yaml.SafeLoader):
    """
    Custom SafeLoader that constructs astropy core objects as well
    as Python tuple and unicode objects.

    This class is not directly instantiated by user code, but instead is
    used to maintain the available constructor functions that are
    called when parsing a YAML stream.  See the `PyYaml documentation
    <https://pyyaml.org/wiki/PyYAMLDocumentation>`_ for details of the
    class signature.
    """

    def _construct_python_tuple(self, node):
        return tuple(self.construct_sequence(node))

    def _construct_python_unicode(self, node):
        return self.construct_scalar(node)


class AstropyDumper(yaml.SafeDumper):
    """
    Custom SafeDumper that represents astropy core objects as well
    as Python tuple and unicode objects.

    This class is not directly instantiated by user code, but instead is
    used to maintain the available representer functions that are
    called when generating a YAML stream from an object.  See the
    `PyYaml documentation <https://pyyaml.org/wiki/PyYAMLDocumentation>`_
    for details of the class signature.
    """

    def _represent_tuple(self, data):
        return self.represent_sequence("tag:yaml.org,2002:python/tuple", data)

    def represent_float(self, data):
        # Override to change repr(data) to str(data) since otherwise all the
        # numpy scalars fail;
        # otherwise, this function is identical to yaml.SafeDumper.represent_float
        # (as of pyyaml 6.0.1)
        if data != data or (data == 0.0 and data == 1.0):
            value = ".nan"
        elif data == self.inf_value:
            value = ".inf"
        elif data == -self.inf_value:
            value = "-.inf"
        else:
            value = str(data).lower()
            # Note that in some cases `repr(data)` represents a float number
            # without the decimal parts.  For instance:
            #   >>> repr(1e17)
            #   '1e17'
            # Unfortunately, this is not a valid float representation according
            # to the definition of the `!!float` tag.  We fix this by adding
            # '.0' before the 'e' symbol.
            if "." not in value and "e" in value:
                value = value.replace("e", ".0e", 1)
        return self.represent_scalar("tag:yaml.org,2002:float", value)


AstropyDumper.add_multi_representer(u.UnitBase, _unit_representer)
AstropyDumper.add_multi_representer(u.FunctionUnitBase, _unit_representer)
AstropyDumper.add_multi_representer(u.StructuredUnit, _unit_representer)
AstropyDumper.add_representer(tuple, AstropyDumper._represent_tuple)
AstropyDumper.add_representer(np.ndarray, _ndarray_representer)
AstropyDumper.add_representer(np.void, _void_representer)
AstropyDumper.add_representer(Time, _time_representer)
AstropyDumper.add_representer(TimeDelta, _timedelta_representer)
AstropyDumper.add_representer(coords.SkyCoord, _skycoord_representer)
AstropyDumper.add_representer(SerializedColumn, _serialized_column_representer)

# Numpy dtypes
AstropyDumper.add_representer(np.bool_, yaml.representer.SafeRepresenter.represent_bool)
AstropyDumper.add_representer(np.str_, yaml.representer.SafeRepresenter.represent_str)
for np_type in [
    np.intc,
    np.intp,
    np.int8,
    np.int16,
    np.int32,
    np.int64,
    np.uint8,
    np.uint16,
    np.uint32,
    np.uint64,
]:
    AstropyDumper.add_representer(
        np_type, yaml.representer.SafeRepresenter.represent_int
    )
for np_type in [np.float16, np.float32, np.float64, np.longdouble]:
    AstropyDumper.add_representer(np_type, AstropyDumper.represent_float)
for np_type in [complex, np.complex64, np.complex128]:
    AstropyDumper.add_representer(np_type, _complex_representer)

AstropyLoader.add_constructor("tag:yaml.org,2002:python/complex", _complex_constructor)
AstropyLoader.add_constructor(
    "tag:yaml.org,2002:python/tuple", AstropyLoader._construct_python_tuple
)
AstropyLoader.add_constructor(
    "tag:yaml.org,2002:python/unicode", AstropyLoader._construct_python_unicode
)
AstropyLoader.add_constructor("!astropy.units.Unit", _unit_constructor)
AstropyLoader.add_constructor("!numpy.ndarray", _ndarray_constructor)
AstropyLoader.add_constructor("!numpy.void", _void_constructor)
AstropyLoader.add_constructor("!astropy.time.Time", _time_constructor)
AstropyLoader.add_constructor("!astropy.time.TimeDelta", _timedelta_constructor)
AstropyLoader.add_constructor(
    "!astropy.coordinates.sky_coordinate.SkyCoord", _skycoord_constructor
)
AstropyLoader.add_constructor(
    "!astropy.table.SerializedColumn", _serialized_column_constructor
)

for cls, tag in (
    (u.Quantity, "!astropy.units.Quantity"),
    (u.Magnitude, "!astropy.units.Magnitude"),
    (u.Dex, "!astropy.units.Dex"),
    (u.Decibel, "!astropy.units.Decibel"),
    (coords.Angle, "!astropy.coordinates.Angle"),
    (coords.Latitude, "!astropy.coordinates.Latitude"),
    (coords.Longitude, "!astropy.coordinates.Longitude"),
    (coords.EarthLocation, "!astropy.coordinates.earth.EarthLocation"),
):
    AstropyDumper.add_multi_representer(cls, _quantity_representer(tag))
    AstropyLoader.add_constructor(tag, _quantity_constructor(cls))

# Add representations, differentials, and built-in frames defined in astropy and in the
# ``astropy.coordinates`` public API.
cls_coords = [
    cls
    for cls in itertools.chain(
        coords.representation.REPRESENTATION_CLASSES.values(),
        coords.representation.DIFFERENTIAL_CLASSES.values(),
        coords.frame_transform_graph.frame_set,
    )
    if cls.__name__ in dir(coords)
]
for cls in cls_coords:
    name = cls.__name__
    tag = "!astropy.coordinates." + name
    AstropyDumper.add_multi_representer(cls, _quantity_representer(tag))
    AstropyLoader.add_constructor(tag, _quantity_constructor(cls))


def load(stream):
    """Parse the first YAML document in a stream using the AstropyLoader and
    produce the corresponding Python object.

    Parameters
    ----------
    stream : str or file-like
        YAML input

    Returns
    -------
    obj : object
        Object corresponding to YAML document
    """
    return yaml.load(stream, Loader=AstropyLoader)


def load_all(stream):
    """Parse the all YAML documents in a stream using the AstropyLoader class and
    produce the corresponding Python object.

    Parameters
    ----------
    stream : str or file-like
        YAML input

    Returns
    -------
    obj : object
        Object corresponding to YAML document

    """
    return yaml.load_all(stream, Loader=AstropyLoader)


def dump(data, stream=None, **kwargs):
    """Serialize a Python object into a YAML stream using the AstropyDumper class.
    If stream is None, return the produced string instead.

    Parameters
    ----------
    data : object
        Object to serialize to YAML
    stream : file-like, optional
        YAML output (if not supplied a string is returned)
    **kwargs
        Other keyword arguments that get passed to yaml.dump()

    Returns
    -------
    out : str or None
        If no ``stream`` is supplied then YAML output is returned as str

    """
    kwargs["Dumper"] = AstropyDumper
    kwargs.setdefault("default_flow_style", None)
    return yaml.dump(data, stream=stream, **kwargs)
