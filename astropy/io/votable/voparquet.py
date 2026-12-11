# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""Reading VOParquet files, Parquet files with VOTable metadata."""

import io
import os
import warnings

from astropy.utils.exceptions import AstropyUserWarning

from .table import parse
from .tree import _resolve_colnumbers

__all__ = ["is_voparquet", "parse_voparquet"]

_VOPARQUET_CONTENT = b"IVOA.VOTable-Parquet.content"
_VOPARQUET_VERSION = b"IVOA.VOTable-Parquet.version"
# The VOParquet version that is read and written.
_SUPPORTED_VERSION = b"1.0"
# Older astropy wrote this into the TABLE, which is not valid VOTable.
_OLD_PARQUET_TAG = b'<ns0:PARQUET type="Parquet-local-XML" />'


def _check_voparquet_metadata(metadata, filename):
    """Raise if not VOParquet, warn if the version is missing or unknown."""
    if _VOPARQUET_CONTENT not in metadata:
        raise ValueError(
            f"{filename} is not a VOParquet file: its metadata "
            f"has no {_VOPARQUET_CONTENT.decode()}"
        )
    version = metadata.get(_VOPARQUET_VERSION)
    if version is None:
        warnings.warn(
            f"{filename} has no {_VOPARQUET_VERSION.decode()} "
            f"in its metadata, reading it as VOParquet {_SUPPORTED_VERSION.decode()}",
            AstropyUserWarning,
        )
    elif version != _SUPPORTED_VERSION:
        warnings.warn(
            f"VOParquet version {version.decode()!r} is not supported, "
            f"reading it as {_SUPPORTED_VERSION.decode()}",
            AstropyUserWarning,
        )


def parse_voparquet(
    source,
    *,
    columns=None,
    verify=None,
    filename=None,
    unit_format=None,
    datatype_mapping=None,
):
    """
    Parses a VOParquet file, and returns a
    `~astropy.io.votable.tree.VOTableFile` object.

    VOParquet is a Parquet file with a VOTable describing its columns in the
    file metadata, see :ref:`votable_voparquet`. The Parquet data is in the
    ``array`` of the first ``TABLE``.

    This requires `pyarrow <https://arrow.apache.org/docs/python/>`_.

    Parameters
    ----------
    source : path-like or file-like
        Path or file-like object of a VOParquet file.

    columns : sequence of str or int, optional
        ``ID`` or position of the ``FIELD`` elements to read. The default is
        to read all of them.

    verify, filename, unit_format, datatype_mapping : optional
        Passed on to `parse`.

    Returns
    -------
    votable : `~astropy.io.votable.tree.VOTableFile` object

    See Also
    --------
    is_voparquet
    """
    import pyarrow.parquet as pq

    if isinstance(source, (str, os.PathLike)):
        source = os.path.expanduser(source)
        if filename is None:
            filename = os.fspath(source)
    name = filename or "source"

    with pq.ParquetFile(source) as parquet_file:
        metadata = parquet_file.metadata.metadata or {}
        _check_voparquet_metadata(metadata, filename=name)

        content = metadata[_VOPARQUET_CONTENT].replace(_OLD_PARQUET_TAG, b"")
        votable = parse(
            io.BytesIO(content),
            verify=verify,
            filename=filename,
            unit_format=unit_format,
            datatype_mapping=datatype_mapping,
        )

        try:
            table = votable.get_first_table()
        except IndexError:
            raise ValueError(f"{name} has no TABLE in its VOTable") from None

        colnumbers = _resolve_colnumbers(table.all_fields, columns)
        table.array = table._read_arrow(parquet_file, colnumbers)
        return votable


def is_voparquet(source):
    """
    Reads the metadata of a file to determine if it is a VOParquet file.

    Parameters
    ----------
    source : path-like or file-like
        Path or file object. If file, it must be opened in binary mode and
        be seekable.

    Returns
    -------
    is_voparquet : bool
        Returns `True` if the given file is a Parquet file with VOTable
        metadata.
    """
    import pyarrow as pa
    import pyarrow.parquet as pq

    position = None
    try:
        if isinstance(source, (str, os.PathLike)):
            source = os.path.expanduser(source)
        else:
            position = source.tell()
        with pq.ParquetFile(source) as parquet_file:
            metadata = parquet_file.metadata.metadata or {}
    except (OSError, pa.ArrowException):
        return False
    finally:
        if position is not None:
            source.seek(position)

    return _VOPARQUET_CONTENT in metadata
