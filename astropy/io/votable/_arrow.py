# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""Conversion between pyarrow columns and VOTable FIELDs and arrays."""

import functools

import numpy as np

from .converters import _make_masked_array

_NUMPY_DTYPES = {
    "boolean": np.bool_,
    "bit": np.bool_,
    "unsignedByte": np.uint8,
    "short": np.int16,
    "int": np.int32,
    "long": np.int64,
    "float": np.float32,
    "double": np.float64,
    "floatComplex": np.complex64,
    "doubleComplex": np.complex128,
}


def _is_variable_list(arrow_type):
    import pyarrow as pa

    return pa.types.is_list(arrow_type) or pa.types.is_large_list(arrow_type)


def _split_arrow_type(arrow_type):
    """
    Split a pyarrow type into its element type and its VOTable arraysize,
    which is None for scalars.
    """
    import pyarrow as pa

    # Peel off outer layer if variable
    variable = _is_variable_list(arrow_type)
    if variable:
        arrow_type = arrow_type.value_type

    dimensions = []
    while pa.types.is_fixed_size_list(arrow_type):
        dimensions.append(str(arrow_type.list_size))
        arrow_type = arrow_type.value_type

    # VOTable gives the fastest varying dimension first.
    dimensions.reverse()
    if variable:
        dimensions.append("*")

    return arrow_type, "x".join(dimensions) or None


@functools.cache
def _arrow_to_votable():
    """
    The VOTable datatype of each pyarrow type that has one. Built on first
    use, as pyarrow is optional.
    """
    import pyarrow as pa

    return {
        pa.bool_(): "boolean",
        pa.uint8(): "unsignedByte",
        pa.int8(): "short",
        pa.int16(): "short",
        pa.uint16(): "int",
        pa.int32(): "int",
        pa.uint32(): "long",
        pa.int64(): "long",
        pa.uint64(): "long",
        pa.float16(): "float",
        pa.float32(): "float",
        pa.float64(): "double",
    }


def _votable_datatype(element_type):
    """
    Return the VOTable datatype for a pyarrow type without list layers, or
    "char" if there is none.
    """
    return _arrow_to_votable().get(element_type, "char")


def votable_datatype_and_arraysize(arrow_type):
    """Return the VOTable ``(datatype, arraysize)`` for a pyarrow type."""
    element_type, arraysize = _split_arrow_type(arrow_type)
    datatype = _votable_datatype(element_type)
    if datatype == "char":
        return "char", "*"
    return datatype, arraysize


def describe_type(datatype, arraysize):
    """Format a datatype and arraysize as FIELD attributes, for messages."""
    text = f'datatype="{datatype}"'
    if arraysize:
        text += f' arraysize="{arraysize}"'
    return text


def _same_arraysize(field_arraysize, arrow_arraysize):
    if field_arraysize and field_arraysize.endswith("*"):
        # VOTable allows "10*", Arrow only has "any number" ("*").
        length, sep, _ = field_arraysize.rpartition("x")
        field_arraysize = f"{length}{sep}*"
    return (field_arraysize or None) == arrow_arraysize


def _is_string(arrow_type):
    import pyarrow as pa

    return (
        pa.types.is_string(arrow_type)
        or pa.types.is_large_string(arrow_type)
        or pa.types.is_string_view(arrow_type)
    )


def _read_as_text(field, arrow_type):
    """
    Whether the column of ``field`` is read as text, one string per row. This
    is for a char FIELD when the values are not strings, or when they are
    lists of strings but the FIELD holds one string per row.
    """
    if field.datatype not in ("char", "unicodeChar"):
        return False
    element_type, arrow_arraysize = _split_arrow_type(arrow_type)
    one_string_per_row = "x" not in (field.arraysize or "")
    return not _is_string(element_type) or (
        arrow_arraysize is not None and one_string_per_row
    )


def field_can_hold(field, arrow_type):
    """Whether ``field`` can hold data of ``arrow_type`` without loss."""
    element_type, arrow_arraysize = _split_arrow_type(arrow_type)
    datatype = _votable_datatype(element_type)

    is_char_field = field.datatype in ("char", "unicodeChar")
    if is_char_field != (datatype == "char"):
        return False

    if is_char_field:
        # The first dimension of a char arraysize is the string length.
        _, _, field_arraysize = (field.arraysize or "").partition("x")
        if _read_as_text(field, arrow_type):
            arrow_arraysize = None
        return _same_arraysize(field_arraysize, arrow_arraysize)

    if not _same_arraysize(field.arraysize, arrow_arraysize):
        return False

    field_dtype = np.dtype(_NUMPY_DTYPES[field.datatype])
    arrow_dtype = np.dtype(_NUMPY_DTYPES[datatype])

    if field_dtype.kind == "b" or arrow_dtype.kind == "b":
        return field_dtype.kind == arrow_dtype.kind

    if field_dtype.kind in "fc" and arrow_dtype.kind in "iu":
        return False

    return np.can_cast(arrow_dtype, field_dtype, casting="safe")


def _to_strings(arrow_array):
    """Return an object array of `str`, with "" for nulls."""
    import pyarrow as pa
    import pyarrow.compute as pc

    try:
        strings = pc.fill_null(pc.cast(arrow_array, pa.large_string()), "")
        return strings.to_numpy(zero_copy_only=False)
    except (pa.ArrowInvalid, pa.ArrowNotImplementedError):
        values = np.empty(len(arrow_array), dtype=object)
        for i, value in enumerate(arrow_array.to_pylist()):
            if value is None:
                value = ""
            elif isinstance(value, bytes):
                value = value.decode("utf-8", errors="replace")
            values[i] = str(value)
        return values


def _to_numpy(arrow_array, dtype):
    """
    Return ``(data, mask)`` for an arrow array, with fixed size lists as extra
    dimensions. Strings are returned as objects when ``dtype`` is object.
    """
    import pyarrow as pa
    import pyarrow.compute as pc

    null = arrow_array.is_null().to_numpy(zero_copy_only=False)

    if pa.types.is_fixed_size_list(arrow_array.type):
        n = len(arrow_array)
        size = arrow_array.type.list_size
        # .values ignores the offset of a sliced array.
        values = arrow_array.values.slice(arrow_array.offset * size, n * size)
        data, mask = _to_numpy(values, dtype)
        data = data.reshape(n, size, *data.shape[1:])
        mask = mask.reshape(n, size, *mask.shape[1:])
        # A null row hides all of its items.
        mask[null] = True
        return data, mask

    if dtype.kind == "O":
        return _to_strings(arrow_array), null

    if pa.types.is_uint64(arrow_array.type):
        largest = pc.max(arrow_array).as_py()
        if largest is not None and largest > np.iinfo(np.int64).max:
            raise ValueError(f"uint64 value {largest} does not fit a VOTable long")

    filled = pc.fill_null(arrow_array, False if dtype.kind == "b" else 0)
    data = filled.to_numpy(zero_copy_only=False).astype(dtype)

    if dtype.kind in "fc":
        data[null] = np.nan
        null = null | np.isnan(data)

    return data, null


def column_to_numpy(arrow_column, field, config, pos):
    """Return ``(data, mask)`` for the column of ``field`` in a TABLE array."""
    arrow_column = arrow_column.combine_chunks()
    row_null = arrow_column.is_null().to_numpy(zero_copy_only=False)
    is_char_field = field.datatype in ("char", "unicodeChar")

    if _read_as_text(field, arrow_column.type):
        variable = False
        data, mask = _to_strings(arrow_column), row_null
    else:
        variable = _is_variable_list(arrow_column.type)
        values = arrow_column.values if variable else arrow_column
        dtype = object if is_char_field else _NUMPY_DTYPES[field.datatype]
        data, mask = _to_numpy(values, np.dtype(dtype))

    null = field.values.null
    if not is_char_field and null is not None and data.dtype.kind in "iu":
        mask = mask | (data == null)

    if is_char_field:
        scalar = getattr(field.converter, "_scalar", field.converter)
        strings = [scalar.parse(s, config, pos)[0] for s in data.ravel().tolist()]
        data = np.array(strings, dtype=scalar.format).reshape(data.shape)

    if not variable:
        return data, mask

    # The offsets index the whole of .values, even for a sliced column.
    offsets = arrow_column.offsets.to_numpy(zero_copy_only=False)
    rows = np.empty(len(arrow_column), dtype=object)
    for i in range(len(arrow_column)):
        start, stop = offsets[i], offsets[i + 1]
        rows[i] = _make_masked_array(data[start:stop], mask[start:stop])
    return rows, row_null
