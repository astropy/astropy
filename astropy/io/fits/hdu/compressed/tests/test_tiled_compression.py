import hashlib
import os
import sys
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_equal

from astropy.io import fits
from astropy.io.fits.hdu.compressed import _tiled_compression
from astropy.io.fits.hdu.compressed._codecs import PLIO1, HCompress1, Rice1
from astropy.io.fits.hdu.compressed._compression import CfitsioException
from astropy.io.fits.hdu.compressed._quantization import Quantize
from astropy.io.fits.hdu.compressed._tiled_compression import _heap_descriptors
from astropy.utils.exceptions import AstropyUserWarning

from .conftest import fitsio_param_to_astropy_param


@pytest.fixture
def canonical_data_base_path():
    return Path(__file__).parent / "data"


@pytest.fixture(
    params=(Path(__file__).parent / "data").glob("m13_*.fits"), ids=lambda x: x.name
)
def canonical_int_hdus(request):
    """
    This fixture provides 4 files downloaded from https://fits.gsfc.nasa.gov/registry/tilecompression.html

    Which are used as canonical tests of data not compressed by Astropy.
    """
    with fits.open(request.param) as hdul:
        yield hdul[1]


@pytest.fixture
def original_int_hdu(canonical_data_base_path):
    with fits.open(canonical_data_base_path / "m13.fits") as hdul:
        yield hdul[0]


def test_canonical_data(original_int_hdu, canonical_int_hdus):
    assert_allclose(original_int_hdu.data, canonical_int_hdus.data)


def test_zblank_support(canonical_data_base_path, tmp_path):
    # This uses a test 12x12 image which contains a NaN value in the [1, 1]
    # pixel - it was compressed using fpack which automatically added a ZBLANK
    # header keyword

    # First, check that the ZBLANK keyword is indeed present in the original
    # compressed FITS file
    with fits.open(
        canonical_data_base_path / "compressed_with_nan.fits",
        disable_image_compression=True,
    ) as hduc:
        assert hduc[1].header["ZBLANK"] == -2147483647

    reference = np.arange(144).reshape((12, 12)).astype(float)
    reference[1, 1] = np.nan

    with fits.open(canonical_data_base_path / "compressed_with_nan.fits") as hdul:
        assert_equal(np.round(hdul[1].data), reference)

    # Now generate a file ourselves and check that the output has the ZBLANK
    # keyword set automatically

    hdu = fits.CompImageHDU(
        data=reference, compression_type="RICE_1", tile_shape=(6, 6)
    )

    hdu.writeto(tmp_path / "test_zblank.fits")

    with fits.open(
        tmp_path / "test_zblank.fits", disable_image_compression=True
    ) as hduc:
        # The ZBLANK value is different from before as we don't preserve it,
        # instead we always write out with the default ZBLANK
        assert hduc[1].header["ZBLANK"] == -2147483648

    with fits.open(tmp_path / "test_zblank.fits") as hdul:
        assert_equal(np.round(hdul[1].data), reference)


def test_integer_blank_support(canonical_data_base_path, tmp_path):
    # This uses a test 64x64 section of the m13 image to which three NaN values are added.
    # It is converted to an integer image with blank values and compressed.
    # Then 3 variations of the BLANK/ZBLANK specification are created by
    # editing the header and compressed data table.
    # When these are read in, the result is a float image that should be the same
    # as the original (including NaNs for blanks).

    with fits.open(canonical_data_base_path / "m13.fits") as hdul:
        # pick a 64x64 pixel subset
        data = hdul[0].data[116:180, 116:180]
        header = hdul[0].header.copy()
        del header["CHECKSUM"]
        del header["DATASUM"]

    # float version of image with NaNs as blanks
    reference = data.astype(np.float32)
    reference[[1, 2, 3], [1, 2, 3]] = np.nan

    # set blanks in the int16 image and BLANK keyword in header
    # choose a blank value that differs from the default
    blank = -16384
    data[np.isnan(reference)] = blank
    header["BLANK"] = blank

    # create the compressed file
    cfile1 = tmp_path / "compressed_with_blank.fits"
    hdu = fits.CompImageHDU(
        data=data, header=header, compression_type="RICE_1", tile_shape=(16, 16)
    )
    hdu.writeto(cfile1, overwrite=True, checksum=False)

    # replace BLANK keyword in header with ZBLANK keyword
    cfile2 = tmp_path / "compressed_with_zblank.fits"
    with fits.open(cfile1, disable_image_compression=True) as hdul:
        assert "ZBLANK" not in hdul[1].header
        hdul[1].header["ZBLANK"] = hdul[1].header["BLANK"]
        del hdul[1].header["BLANK"]
        hdul.writeto(cfile2, overwrite=True, checksum=False)

    # replace ZBLANK in header with with ZBLANK in table column
    # This creates a file structure that is unlikely to be encountered in the wild
    # but that is apparently allowed by the FITS standard.
    # Two versions are created, one without the BLANK keyword and one with it.
    cfile3 = tmp_path / "compressed_with_zblank_column.fits"
    cfile4 = tmp_path / "compressed_with_zblank_column_and_blank.fits"
    with fits.open(cfile2, disable_image_compression=True) as hdul:
        phdu = hdul[0]
        thdu = hdul[1]
        orig_table = hdul[1].data
        orig_cols = orig_table.columns
        zblank = thdu.header["ZBLANK"]
        new_cols = fits.ColDefs(
            [
                fits.Column(
                    name="COMPRESSED_DATA",
                    format="1PB()",
                    array=thdu.data.field("COMPRESSED_DATA"),
                ),
                fits.Column(
                    name="ZBLANK",
                    format="I",
                    array=np.zeros(len(orig_table), dtype=np.int32) + zblank,
                ),
            ]
        )
        new_thdu = fits.BinTableHDU.from_columns(new_cols, header=thdu.header)
        del new_thdu.header["ZBLANK"]
        new_hdul = fits.HDUList([phdu, new_thdu])
        new_hdul.writeto(cfile3, overwrite=True, checksum=False)
        new_thdu.header["BLANK"] = blank
        new_hdul = fits.HDUList([phdu, new_thdu])
        new_hdul.writeto(cfile4, overwrite=True, checksum=False)

    # now test the 4 files to confirm they all uncompress correctly
    for filename in (cfile1, cfile2, cfile4):
        with fits.open(canonical_data_base_path / filename) as hdul:
            assert_equal(hdul[1].data, reference)
            # ensure that the uncompressed header is created with BLANK keyword
            assert hdul[1].header.get("BLANK") == blank

    # this one generates an expected warning
    with pytest.warns(
        AstropyUserWarning,
        match="Setting default value -32768 for missing BLANK keyword in compressed extension",
    ):
        with fits.open(cfile3) as hdul:
            assert_equal(hdul[1].data, reference)
            assert hdul[1].header.get("BLANK") == -32768


@pytest.mark.parametrize(
    ("shape", "tile_shape"),
    (
        ([10, 10], [5, 5]),  # something for HCOMPRESS
        ([5, 5, 5], [5, 5, 5]),
        # ([5, 5, 5], [5, 5, 1]),  # something for HCOMPRESS
        ([10, 15, 20], [5, 5, 5]),
        ([10, 5, 12], [5, 5, 5]),
        # TODO: There's a stupid bit of code in CompImageHDU which stops this working.
        # ([2, 3, 4, 5], [1, 1, 2, 3]),
        ([2, 3, 4, 5], [5, 5, 1, 1]),
    ),
)
def test_roundtrip_high_D(
    numpy_rng, compression_type, compression_param, tmp_path, dtype, shape, tile_shape
):
    if compression_type == "HCOMPRESS_1" and (
        # We don't have at least a 2D image
        len(shape) < 2
        or
        # We don't have 2D tiles
        np.count_nonzero(np.array(tile_shape) != 1) != 2
        or
        # TODO: The following restrictions can be lifted with some extra work.
        # The tile is not the first two dimensions of the data
        tile_shape[0] == 1
        or tile_shape[1] == 1
        or
        # The tile dimensions not an integer multiple of the array dims
        np.count_nonzero(np.array(shape[:2]) % tile_shape[:2]) != 0
    ):
        pytest.xfail("HCOMPRESS requires 2D tiles.")
    if (
        compression_type == "PLIO_1"
        and np.dtype(dtype).kind == "u"
        and np.dtype(dtype).itemsize >= 2
    ):
        pytest.xfail("PLIO_1 cannot encode unsigned multi-byte integers")
    random = numpy_rng.uniform(high=255, size=shape)
    # Set first value to be exactly zero as zero values require special treatment
    # for SUBTRACTIVE_DITHER_2
    random.ravel()[0] = 0.0
    original_data = random.astype(dtype)

    dtype_sanitizer = {
        ">": "big",
        "<": "little",
        "=": "native",
    }
    filename = (
        tmp_path / f"{compression_type}_{dtype[1:]}_{dtype_sanitizer[dtype[0]]}.fits"
    )

    param = fitsio_param_to_astropy_param(compression_param)
    hdu = fits.CompImageHDU(
        data=original_data,
        compression_type=compression_type,
        tile_shape=tile_shape,
        **param,
    )
    hdu.writeto(filename)

    atol = 0
    if compression_param.get("qmethod", None) is not None:
        # This is a horrific hack We are comparing quantized data to unquantized
        # data here, so there can be pretty large differences.  What this test
        # is really checking for is arrays which are *completely* different,
        # which would indicate the compression has not worked.
        atol = 17

    with fits.open(filename) as hdul:
        a = hdul[1].data
        np.testing.assert_allclose(original_data, hdul[1].data, atol=atol)


def test_plio_1_out_of_range():
    pc = PLIO1(tilesize=10)
    data = np.arange(-10, 0).astype(np.int32)

    with pytest.raises(ValueError):
        pc.encode(data)


@pytest.mark.parametrize("tilesize", [1, 4, 5, 100, 4096, 10000])
def test_plio_1_incompressible(tilesize):
    # Regression test for a bug that caused a buffer overflow when compressing
    # data for which consecutive pixels differ by more than 4095, since the
    # compressed data then requires three 16-bit words per pixel.

    codec = PLIO1(tilesize=tilesize)

    data = np.ones(tilesize, dtype=np.int32)
    data[::2] = 2**24 - 1
    cbytes = codec.encode(data)
    assert len(cbytes) > 4 * tilesize
    assert_equal(codec.decode(_as_array(cbytes)), data)

    data = np.random.default_rng(12345).integers(0, 2**24, tilesize, dtype=np.int32)
    assert_equal(codec.decode(_as_array(codec.encode(data))), data)


def test_plio_1_incompressible_image(tmp_path):
    data = np.random.default_rng(12345).integers(0, 2**15, (256, 256), dtype=np.int32)
    filename = tmp_path / "test.fits"
    fits.CompImageHDU(data, compression_type="PLIO_1", tile_shape=(256, 256)).writeto(
        filename
    )
    with fits.open(filename) as hdul:
        assert_equal(hdul[1].data, data)


def test_plio_1_encode_inconsistent_tilesize():
    data = np.arange(10, dtype=np.int32)
    with pytest.raises(ValueError, match="inconsistent with the size of the data"):
        PLIO1(tilesize=11).encode(data)
    with pytest.raises(ValueError, match="inconsistent with the size of the data"):
        PLIO1(tilesize=-1).encode(data)


def test_plio_1_decode_truncated():
    # Regression test for out-of-bounds reads when the compressed data is
    # shorter than the length given in the header of the line list.

    codec = PLIO1(tilesize=100)
    data = np.arange(1, 101, dtype=np.int32)
    cbytes = codec.encode(data)

    assert_equal(codec.decode(_as_array(cbytes)), data)

    for length in range(1, len(cbytes) - 1):
        with pytest.raises(ValueError, match="truncated or corrupt"):
            codec.decode(_as_array(cbytes[:length]))

    # Trailing bytes after the end of the line list are ignored
    assert_equal(codec.decode(_as_array(cbytes + b"\x00" * 7)), data)


@pytest.mark.parametrize("tilesize", [0, -1])
def test_plio_1_decode_invalid_tilesize(tilesize):
    cbytes = PLIO1(tilesize=10).encode(np.arange(10, dtype=np.int32))
    with pytest.raises(ValueError, match="tile size is invalid"):
        PLIO1(tilesize=tilesize).decode(_as_array(cbytes))


def test_rice_1_invalid_decode_settings():
    # Regression test for crashes when decoding RICE_1 tiles with a tile size
    # or block size taken from a crafted header that does not match the data.
    codec = Rice1(blocksize=32, bytepix=4, tilesize=100)
    cbytes = codec.encode(np.arange(100, dtype=np.int32))

    # A huge tile size used to result in an unchecked allocation followed by an
    # out-of-bounds write rather than a clean error.
    # Depending on the allocator this raises MemoryError, or cfitsio detects the
    # short stream; either way it no longer crashes the interpreter.
    with pytest.raises((ValueError, MemoryError, CfitsioException)):
        Rice1(blocksize=32, bytepix=4, tilesize=2**30 + 1).decode(_as_array(cbytes))

    for tilesize in (0, -1):
        with pytest.raises(ValueError, match="tile size is invalid"):
            Rice1(blocksize=32, bytepix=4, tilesize=tilesize).decode(_as_array(cbytes))

    for blocksize in (0, -1):
        with pytest.raises(ValueError, match="block size is invalid"):
            Rice1(blocksize=blocksize, bytepix=4, tilesize=100).decode(
                _as_array(cbytes)
            )


def test_rice_1_invalid_encode_settings():
    data = np.arange(100, dtype=np.int32)
    for blocksize in (0, -1):
        with pytest.raises(ValueError, match="block size is invalid"):
            Rice1(blocksize=blocksize, bytepix=4, tilesize=100).encode(data)


@pytest.mark.parametrize("seed", [0, -1, -37, -9999])
def test_non_positive_dither_seed(tmp_path, seed):
    # Regression test for an out-of-bounds read of the table of random numbers
    # used for dithering when ZDITHER0 is zero or negative. The random number
    # sequence repeats every 10000 rows, so such seeds should give the same
    # result as the seed shifted by 10000.
    data = np.random.default_rng(0).normal(size=(64, 64)).astype(np.float32)

    def read_with_seed(dither_seed):
        filename = tmp_path / f"seed_{dither_seed}.fits"
        fits.CompImageHDU(
            data,
            compression_type="RICE_1",
            tile_shape=(16, 64),
            quantize_method=1,
            dither_seed=500,
        ).writeto(filename)
        with fits.open(filename, mode="update", disable_image_compression=True) as hdul:
            hdul[1].header["ZDITHER0"] = dither_seed
        with fits.open(filename) as hdul:
            return hdul[1].data.copy()

    assert_equal(read_with_seed(seed), read_with_seed(seed + 10000))


@pytest.mark.parametrize("bitpix", [-32, -64])
def test_unquantize_invalid_bytepix(bitpix):
    # Regression test for uninitialized memory being returned when unquantizing
    # tiles stored as 8-byte integers, which can happen for GZIP_1 or
    # NOCOMPRESS tiles in a crafted file.
    q = Quantize(row=1, dither_method=1, quantize_level=None, bitpix=bitpix)
    with pytest.raises(ValueError, match="1, 2 or 4 byte integers"):
        q.decode_quantized(np.arange(100, dtype=np.int64), 1.0, 0.0)


def test_invalid_tile(tmp_path):
    # Regression test for a bug that caused a segmentation fault if the data
    # for a tile would have resulted in a warning

    m13_rice_path = Path(__file__).parent / "data" / "m13_rice.fits"

    # For this test, we will change the length of the first chunk so that it is
    # invalid. To do this, we just change the bytes directly so we first check
    # a checksum of the file to make sure it is as we expect to start with.

    with open(m13_rice_path, "rb") as f:
        content = f.read()

    assert hashlib.sha256(content).hexdigest()[:8] == "de6d2f69"

    # We change bytes 8640 to 8643 which are the length of the first tile:

    assert content[8640:8644] == b"\x00\x00\x00\x96"

    with open(tmp_path / "m13_corrupted.fits", "wb") as f:
        f.write(content[:8640])
        f.write(b"\x00\x00\x00\x95")
        f.write(content[8644:])

    with fits.open(tmp_path / "m13_corrupted.fits") as hdulist:
        # Access the data to make sure we decompress it
        with pytest.raises(
            CfitsioException,
            match="decompression error: hit end of compressed byte stream",
        ):
            hdulist[1].data.sum()


def test_hcompress_tile_shape_mismatch(tmp_path):
    # Check that an error is raised if the dimensions stored in an HCOMPRESS_1
    # compressed stream do not match the tile shape given in the header.

    data = np.arange(128 * 128, dtype=np.int32).reshape((128, 128))
    hdu = fits.CompImageHDU(data, compression_type="HCOMPRESS_1", tile_shape=(128, 128))
    hdu.writeto(tmp_path / "original.fits")

    # Change the image and tile shape in the header without changing the
    # compressed data.
    raw = (tmp_path / "original.fits").read_bytes()
    for keyword in ("ZNAXIS1", "ZNAXIS2", "ZTILE1", "ZTILE2"):
        original = f"{keyword:8s}= {128:20d}".encode("ascii")
        assert raw.count(original) == 1
        raw = raw.replace(original, f"{keyword:8s}= {64:20d}".encode("ascii"))
    (tmp_path / "crafted.fits").write_bytes(raw)

    with fits.open(tmp_path / "crafted.fits") as hdul:
        with pytest.raises(
            ValueError, match=r"dimensions \(128, 128\) but expected \(64, 64\)"
        ):
            hdul[1].data


def _as_array(cbytes):
    return np.frombuffer(cbytes, dtype=np.uint8)


@pytest.mark.parametrize("bytepix", (4, 8))
def test_hcompress_decode_invalid_stream(bytepix):
    codec = HCompress1(scale=0, smooth=False, bytepix=bytepix, nx=6, ny=10)
    data = np.arange(60, dtype=f"i{bytepix}")
    cbytes = codec.encode(data)

    assert_equal(codec.decode(_as_array(cbytes)), data)

    # Stream dimensions with the same number of pixels but a different shape
    settings = {"scale": 0, "smooth": False, "bytepix": bytepix}
    with pytest.raises(ValueError, match=r"dimensions \(6, 10\) but expected"):
        HCompress1(nx=10, ny=6, **settings).decode(_as_array(cbytes))

    # Stream dimensions that are smaller than the tile
    with pytest.raises(ValueError, match=r"dimensions \(6, 10\) but expected"):
        HCompress1(nx=12, ny=10, **settings).decode(_as_array(cbytes))

    # Zero or negative dimensions in the stream
    for value in (0, -6):
        crafted = cbytes[:2] + value.to_bytes(4, "big", signed=True) + cbytes[6:]
        with pytest.raises(ValueError, match="but expected"):
            codec.decode(_as_array(crafted))

    # Invalid magic code and truncated header
    with pytest.raises(ValueError, match="truncated or corrupt"):
        codec.decode(_as_array(b"\x00\x00" + cbytes[2:]))
    with pytest.raises(ValueError, match="truncated or corrupt"):
        codec.decode(_as_array(cbytes[:24]))

    # Invalid tile dimensions
    for nx, ny in [(0, 10), (-6, 10), (2**16, 2**16)]:
        with pytest.raises(ValueError, match="tile dimensions are invalid"):
            HCompress1(nx=nx, ny=ny, **settings).decode(_as_array(cbytes))


@pytest.mark.parametrize("bytepix", (0, 3, 8))
def test_rice_decode_invalid_bytepix(bytepix):
    # Only BYTEPIX values of 1, 2 and 4 are supported
    data = np.arange(64, dtype="i4")
    cbytes = Rice1(blocksize=32, bytepix=4, tilesize=64).encode(data)
    with pytest.raises(ValueError, match="1, 2 or 4 byte integers"):
        Rice1(blocksize=32, bytepix=bytepix, tilesize=64).decode(_as_array(cbytes))


def test_gzip_level(tmp_path):
    # Make sure we can set the compression level for gzip with gzip_level and
    # that higher compression level means smaller files.

    reference = np.tri(400)

    hdu0 = fits.CompImageHDU(
        data=reference, compression_type="GZIP_2", tile_shape=(100, 100), gzip_level=0
    )
    hdu0.writeto(tmp_path / "gzip_level_0.fits")

    hdu1 = fits.CompImageHDU(
        data=reference, compression_type="GZIP_2", tile_shape=(100, 100), gzip_level=1
    )
    hdu1.writeto(tmp_path / "gzip_level_1.fits")

    hdu2 = fits.CompImageHDU(
        data=reference, compression_type="GZIP_2", tile_shape=(100, 100), gzip_level=9
    )

    hdu2.writeto(tmp_path / "gzip_level_9.fits")

    size0 = os.path.getsize(tmp_path / "gzip_level_0.fits")
    size1 = os.path.getsize(tmp_path / "gzip_level_1.fits")
    size9 = os.path.getsize(tmp_path / "gzip_level_9.fits")

    assert size9 < size1 < size0


def test_heap_descriptors_beyond_2gib(tmp_path, monkeypatch):
    # Regression test for https://github.com/astropy/astropy/issues/15482

    # Like CFITSIO, 'P' descriptors are read as unsigned 32-bit integers, which
    # allows heaps of up to 4 GiB. Negative 'Q' descriptors are invalid.
    p_descriptors = np.array([[1, 2**31 - 1], [1, -(2**31)], [1, -1]], dtype=">i4")
    assert_equal(
        _heap_descriptors(p_descriptors), [[1, 2**31 - 1], [1, 2**31], [1, 2**32 - 1]]
    )
    with pytest.raises(ValueError, match="Negative heap descriptor"):
        _heap_descriptors(np.array([[1, -1]], dtype=">i8"))

    # Adding 'P' descriptors to a heap position beyond 2**31 bytes in the file
    # used to overflow. Rather than writing a 2 GiB file, pretend the HDU
    # starts 2**31 bytes later and map reads back to the real position.
    data = np.arange(4 * 16 * 16, dtype=np.int16).reshape(4, 16, 16)
    fits.CompImageHDU(data, tile_shape=(1, 16, 16)).writeto(tmp_path / "test.fits")
    with fits.open(tmp_path / "test.fits") as hdul:
        bintable = hdul[1]._bintable
        assert bintable.header["TFORM1"].startswith("1PB")
        get_raw_data = bintable._get_raw_data
        monkeypatch.setattr(bintable, "_data_offset", bintable._data_offset + 2**31)
        monkeypatch.setattr(
            bintable,
            "_get_raw_data",
            lambda shape, code, offset: get_raw_data(shape, code, offset - 2**31),
        )
        assert_equal(hdul[1].section[1:3], data[1:3])


@pytest.mark.skipif(sys.maxsize < 2**32, reason="requires 64-bit system")
def test_descriptor_format_large_data(tmp_path, monkeypatch):
    # Offsets in 'P' descriptors are signed 32-bit integers, so 'Q' descriptors
    # are used once the data are larger than 2**31 - 1 bytes. Broadcast arrays
    # avoid allocating that much memory.
    for shape, tform in [((2**15, 2**16 - 1), "1PB"), ((2**15, 2**16), "1QB")]:
        hdu = fits.CompImageHDU(np.broadcast_to(np.uint8(0), shape))
        assert hdu._get_bintable_without_data().header["TFORM1"] == tform

    # Data can grow when compressed, so offsets that still do not fit in 'P'
    # descriptors raise an error instead of silently wrapping. Pretend each
    # tile compresses to 1 GiB without allocating it.
    class LargeTile:
        def __len__(self):
            return 2**30

    monkeypatch.setattr(
        _tiled_compression, "_compress_tile", lambda *args, **kwargs: LargeTile()
    )
    hdu = fits.CompImageHDU(np.zeros((3, 4, 4), dtype=np.int16), tile_shape=(1, 4, 4))
    with pytest.raises(ValueError, match="too large to be stored with 'P' descriptors"):
        hdu.writeto(tmp_path / "test.fits")
