#define NPY_NO_DEPRECATED_API NPY_1_7_API_VERSION
#define PY_SSIZE_T_CLEAN

#include <Python.h>
#include <fits_hcompress.h>
#include <fits_hdecompress.h>
#include <pliocomp.h>
#include <quantize.h>
#include <unquantize.h>
#include <ricecomp.h>

/* The following is needed in order to avoid compilation warnings related to calloc() */
#include <stdlib.h>
#include <limits.h>

/* Define docstrings */
static char module_docstring[] = "Core compression/decompression functions wrapped from cfitsio.";
static char compress_plio_1_c_docstring[] = "Compress data using PLIO_1";
static char decompress_plio_1_c_docstring[] = "Decompress data using PLIO_1";
static char compress_rice_1_c_docstring[] = "Compress data using RICE_1";
static char decompress_rice_1_c_docstring[] = "Decompress data using RICE_1";
static char compress_hcompress_1_c_docstring[] = "Compress data using HCOMPRESS_1";
static char decompress_hcompress_1_c_docstring[] = "Decompress data using HCOMPRESS_1";
static char quantize_float_c_docstring[] = "Quantize float data";
static char quantize_double_c_docstring[] = "Quantize float data";
static char unquantize_float_c_docstring[] = "Unquantize data to float";
static char unquantize_double_c_docstring[] = "Unquantize data to double";

/* Declare the C functions here. */
static PyObject *compress_plio_1_c(PyObject *self, PyObject *args);
static PyObject *decompress_plio_1_c(PyObject *self, PyObject *args);
static PyObject *compress_rice_1_c(PyObject *self, PyObject *args);
static PyObject *decompress_rice_1_c(PyObject *self, PyObject *args);
static PyObject *compress_hcompress_1_c(PyObject *self, PyObject *args);
static PyObject *decompress_hcompress_1_c(PyObject *self, PyObject *args);
static PyObject *quantize_float_c(PyObject *self, PyObject *args);
static PyObject *quantize_double_c(PyObject *self, PyObject *args);
static PyObject *unquantize_float_c(PyObject *self, PyObject *args);
static PyObject *unquantize_double_c(PyObject *self, PyObject *args);
static PyObject *CfitsioException = NULL;

/* Define the methods that will be available on the module. */
static PyMethodDef module_methods[] = {
    {"compress_plio_1_c", compress_plio_1_c, METH_VARARGS, compress_plio_1_c_docstring},
    {"decompress_plio_1_c", decompress_plio_1_c, METH_VARARGS, decompress_plio_1_c_docstring},
    {"compress_rice_1_c", compress_rice_1_c, METH_VARARGS, compress_rice_1_c_docstring},
    {"decompress_rice_1_c", decompress_rice_1_c, METH_VARARGS, decompress_rice_1_c_docstring},
    {"compress_hcompress_1_c",
     compress_hcompress_1_c,
     METH_VARARGS,
     compress_hcompress_1_c_docstring},
    {"decompress_hcompress_1_c",
     decompress_hcompress_1_c,
     METH_VARARGS,
     decompress_hcompress_1_c_docstring},
    {"quantize_float_c", quantize_float_c, METH_VARARGS, quantize_float_c_docstring},
    {"quantize_double_c", quantize_double_c, METH_VARARGS, quantize_double_c_docstring},
    {"unquantize_float_c", unquantize_float_c, METH_VARARGS, unquantize_float_c_docstring},
    {"unquantize_double_c", unquantize_double_c, METH_VARARGS, unquantize_double_c_docstring},
    {NULL, NULL, 0, NULL}
};

/* This is the function that is called on import. */
static PyModuleDef compression = {
    PyModuleDef_HEAD_INIT,
    "_compression",
    module_docstring,
    -1,
    module_methods,
};

PyMODINIT_FUNC PyInit__compression(void)
{
    PyObject *m;
    m = PyModule_Create(&compression);

    /* Initialize new exception object */
    CfitsioException = PyErr_NewException("_compression.CfitsioException", NULL, NULL);

    /* Add exception object to your module */
    PyModule_AddObject(m, "CfitsioException", CfitsioException);

    return m;
};

// Some of the cfitsio compression functions use this function to put an error
// message on the stack.  We provide an implementation which sets the Python
// error state with our custom exception type, and the message provided by the
// cfitsio call.  In our wrapper functions we can then check if the Python error
// state is set and then return NULL to raise the error.
void ffpmsg(const char *err_message)
{
    PyGILState_STATE gstate;
    gstate = PyGILState_Ensure();
    PyErr_SetString(CfitsioException, err_message);
    PyGILState_Release(gstate);
}

/* PLIO/IRAF compression */

static PyObject *compress_plio_1_c(PyObject *self, PyObject *args)
{

    const char *str;
    char *buf;
    Py_ssize_t count;
    PyObject *result;

    size_t maxelem;
    int tilesize;
    short *compressed_values;
    int compressed_length;
    int *decompressed_values;

    if (!PyArg_ParseTuple(args, "y#i", &str, &count, &tilesize)) {
        return NULL;
    }

    if (tilesize < 0 || (size_t)count / sizeof(int) < (size_t)tilesize) {
        PyErr_SetString(
            PyExc_ValueError, "PLIO tile size is inconsistent with the size of the data."
        );
        return (PyObject *)NULL;
    }

    decompressed_values = (int *)str;

    for (int ii = 0; ii < tilesize; ii++) {
        if (decompressed_values[ii] < 0 || decompressed_values[ii] > 16777215) {
            /* plio algorithm only supports positive 24 bit ints */
            PyErr_SetString(PyExc_ValueError, "data out of range for PLIO compression (0 - 2**24)");
            return (PyObject *)NULL;
        }
    }

    // For PLIO imcomp_calc_max_elem in cfitsio assumes that the line list will
    // not need more than two 16-bit words per pixel, but this is not enough
    // for data in which many consecutive pixels differ by more than 4095, as
    // each such pixel is encoded as two words that set the new value followed
    // by one word for the run of pixels with that value. The line list also
    // starts with a seven word header, so the worst case scenario is a list
    // with 3 * tilesize + 7 words.
    maxelem = (size_t)tilesize * 3 + 7;

    compressed_values = (short *)calloc(maxelem, sizeof(short));

    if (compressed_values == NULL) {
        return PyErr_NoMemory();
    }

    compressed_length = pl_p2li(decompressed_values, 1, compressed_values, tilesize);

    if (PyErr_Occurred() != NULL) {
        // If an error condition inside the cfitsio function, the call inside
        // cfitsio should have called the ffpmsg function which sets the Python
        // exception, so we just return here to raise an error.
        free(compressed_values);
        return (PyObject *)NULL;
    }

    buf = (char *)compressed_values;

    result = Py_BuildValue("y#", buf, (Py_ssize_t)compressed_length * 2);
    free(buf);
    return result;
}

static PyObject *decompress_plio_1_c(PyObject *self, PyObject *args)
{

    const char *str;
    char *buf;
    Py_ssize_t count;
    PyObject *result;

    int tilesize;
    int npix;
    size_t srclen;

    short *compressed_values;
    int *decompressed_values;

    if (!PyArg_ParseTuple(args, "y#i", &str, &count, &tilesize)) {
        return NULL;
    }

    if (tilesize <= 0) {
        PyErr_SetString(PyExc_ValueError, "PLIO tile size is invalid.");
        return (PyObject *)NULL;
    }

    compressed_values = (short *)str;
    srclen = (size_t)count / sizeof(short);

    // pl_l2pi reads the length of the line list from its header before doing
    // any bounds checking. The third word is the length for the old format
    // of the header, and if it is not positive the length is instead stored
    // in the fourth and fifth words, so we make sure these are present.
    if (srclen < 3 || (compressed_values[2] <= 0 && srclen < 5)) {
        PyErr_SetString(PyExc_ValueError, "PLIO compressed data is truncated or corrupt.");
        return (PyObject *)NULL;
    }

    decompressed_values = (int *)calloc(tilesize, sizeof(int));

    if (decompressed_values == NULL) {
        return PyErr_NoMemory();
    }

    npix = pl_l2pi(compressed_values, srclen, 1, decompressed_values, tilesize);

    if (PyErr_Occurred() != NULL) {
        // If an error condition inside the cfitsio function, the call inside
        // cfitsio should have called the ffpmsg function which sets the Python
        // exception, so we just return here to raise an error.
        free(decompressed_values);
        return (PyObject *)NULL;
    }

    // pl_l2pi returns a negative value if the line list extends beyond the
    // end of the compressed data.
    if (npix < 0) {
        PyErr_SetString(PyExc_ValueError, "PLIO compressed data is truncated or corrupt.");
        free(decompressed_values);
        return (PyObject *)NULL;
    }

    buf = (char *)decompressed_values;

    result = Py_BuildValue("y#", buf, (Py_ssize_t)tilesize * sizeof(int));
    free(buf);
    return result;
}

/* RICE compression */

static PyObject *compress_rice_1_c(PyObject *self, PyObject *args)
{

    const char *str;
    Py_ssize_t count;
    PyObject *result;

    int blocksize, bytepix;

    int maxelem;
    unsigned char *compressed_values;
    int compressed_length;
    signed char *decompressed_values_byte;
    short *decompressed_values_short;
    int *decompressed_values_int;

    if (!PyArg_ParseTuple(args, "y#ii", &str, &count, &blocksize, &bytepix)) {
        return NULL;
    }

    // cfitsio only provides Rice encoders for 1, 2 and 4 byte integers
    if (bytepix != 1 && bytepix != 2 && bytepix != 4) {
        PyErr_SetString(PyExc_ValueError, "Rice can only work with 1, 2 or 4 byte integers.");
        return (PyObject *)NULL;
    }

    // A zero block size would lead to a division by zero below.
    if (blocksize <= 0) {
        PyErr_SetString(PyExc_ValueError, "Rice block size is invalid.");
        return (PyObject *)NULL;
    }

    // maxelem adapted from cfitsio's imcomp_calc_max_elem function
    maxelem = count + count / bytepix / blocksize + 2 + 4;

    compressed_values = (unsigned char *)malloc(maxelem);

    if (compressed_values == NULL) {
        return PyErr_NoMemory();
    }

    Py_BEGIN_ALLOW_THREADS

        if (bytepix == 1)
    {
        decompressed_values_byte = (signed char *)str;
        compressed_length = fits_rcomp_byte(
            decompressed_values_byte, (int)count, compressed_values, count * 16, blocksize
        );
    }
    else if (bytepix == 2)
    {
        decompressed_values_short = (short *)str;
        compressed_length = fits_rcomp_short(
            decompressed_values_short, (int)count / 2, compressed_values, count * 16, blocksize
        );
    }
    else
    {
        decompressed_values_int = (int *)str;
        compressed_length = fits_rcomp(
            decompressed_values_int, (int)count / 4, compressed_values, count * 16, blocksize
        );
    }

    Py_END_ALLOW_THREADS

        if (PyErr_Occurred() != NULL)
    {
        // If an error condition inside the cfitsio function, the call inside
        // cfitsio should have called the ffpmsg function which sets the Python
        // exception, so we just return here to raise an error.
        return (PyObject *)NULL;
    }

    result = Py_BuildValue("y#", compressed_values, compressed_length);
    free(compressed_values);
    return result;
}

static PyObject *decompress_rice_1_c(PyObject *self, PyObject *args)
{

    const char *str;
    char *dbytes;
    Py_ssize_t count;
    PyObject *result;

    int blocksize, bytepix, tilesize;

    unsigned char *compressed_values;
    unsigned char *decompressed_values_byte;
    unsigned short *decompressed_values_short;
    unsigned int *decompressed_values_int;

    if (!PyArg_ParseTuple(args, "y#iii", &str, &count, &blocksize, &bytepix, &tilesize)) {
        return NULL;
    }

    // cfitsio only provides Rice decoders for 1, 2 and 4 byte integers
    if (bytepix != 1 && bytepix != 2 && bytepix != 4) {
        PyErr_SetString(PyExc_ValueError, "Rice can only work with 1, 2 or 4 byte integers.");
        return (PyObject *)NULL;
    }

    if (tilesize <= 0) {
        PyErr_SetString(PyExc_ValueError, "Rice tile size is invalid.");
        return (PyObject *)NULL;
    }

    if (blocksize <= 0) {
        PyErr_SetString(PyExc_ValueError, "Rice block size is invalid.");
        return (PyObject *)NULL;
    }

    // Allocate the output buffer up front and outside the thread-released
    // block so that we can report an allocation failure as a Python
    // exception. On 32-bit platforms the size in bytes of a large tile does
    // not fit in a size_t, so we check this before computing it.
    if ((size_t)tilesize > (size_t)PY_SSIZE_T_MAX / (size_t)bytepix) {
        return PyErr_NoMemory();
    }

    dbytes = (char *)malloc((size_t)tilesize * bytepix);

    if (dbytes == NULL) {
        return PyErr_NoMemory();
    }

    Py_BEGIN_ALLOW_THREADS

        compressed_values = (unsigned char *)str;

    if (bytepix == 1) {
        decompressed_values_byte = (unsigned char *)dbytes;
        fits_rdecomp_byte(
            compressed_values, (int)count, decompressed_values_byte, tilesize, blocksize
        );
    }
    else if (bytepix == 2) {
        decompressed_values_short = (unsigned short *)dbytes;
        fits_rdecomp_short(
            compressed_values, (int)count, decompressed_values_short, tilesize, blocksize
        );
    }
    else {
        decompressed_values_int = (unsigned int *)dbytes;
        fits_rdecomp(compressed_values, (int)count, decompressed_values_int, tilesize, blocksize);
    }

    Py_END_ALLOW_THREADS

        if (PyErr_Occurred() != NULL)
    {
        // If an error condition inside the cfitsio function, the call inside
        // cfitsio should have called the ffpmsg function which sets the Python
        // exception, so we just return here to raise an error.
        free(dbytes);
        return (PyObject *)NULL;
    }

    result = Py_BuildValue("y#", dbytes, (Py_ssize_t)tilesize * bytepix);
    free(dbytes);
    return result;
}

/* HCompress compression */

static PyObject *compress_hcompress_1_c(PyObject *self, PyObject *args)
{

    const char *str;
    Py_ssize_t count;
    PyObject *result;

    int bytepix, nx, ny, scale;
    int status = 0; // Important to initialize this to zero otherwise will fail silently

    int maxelem;
    char *compressed_values;
    int *decompressed_values_int;
    long buffer_size;
    long long *decompressed_values_longlong;

    if (!PyArg_ParseTuple(args, "y#iiii", &str, &count, &nx, &ny, &scale, &bytepix)) {
        return NULL;
    }

    if (bytepix != 4 && bytepix != 8) {
        PyErr_SetString(PyExc_ValueError, "HCompress can only work with 4 or 8 byte integers.");
        return (PyObject *)NULL;
    }

    if ((nx < 4) || (ny < 4)) {
        PyErr_SetString(PyExc_ValueError, "HCOMPRESS requires tiles of at least 4x4 pixels.");
        return (PyObject *)NULL;
    }

    if (count != (Py_ssize_t)nx * ny * bytepix) {
        PyErr_SetString(
            PyExc_ValueError,
            "The tile dimensions and dtype do not match the number of bytes provided."
        );
        return (PyObject *)NULL;
    }

    Py_BEGIN_ALLOW_THREADS

        // maxelem adapted from cfitsio's imcomp_calc_max_elem function
        maxelem = count / 4 * 2.2 + 26;

    // Apparently with the above calculation we can still end up allocating too
    // small of a buffer, this could never happen by more than 32 bytes
    // riiiiiight.
    // TODO: Do a small buffer calculation to tune this number like we did for PLIO
    compressed_values = (char *)calloc(maxelem + 4, sizeof(long long));
    buffer_size = (maxelem + 4) * sizeof(long long);

    if (bytepix == 4) {
        decompressed_values_int = (int *)str;
        fits_hcompress(
            decompressed_values_int, ny, nx, scale, compressed_values, &buffer_size, &status
        );
    }
    else {
        decompressed_values_longlong = (long long *)str;
        fits_hcompress64(
            decompressed_values_longlong, ny, nx, scale, compressed_values, &buffer_size, &status
        );
    }

    Py_END_ALLOW_THREADS

        if (PyErr_Occurred() != NULL)
    {
        // If an error condition inside the cfitsio function, the call inside
        // cfitsio should have called the ffpmsg function which sets the Python
        // exception, so we just return here to raise an error.
        return (PyObject *)NULL;
    }

    if (status != 0) {
        PyErr_SetString(
            PyExc_ValueError, "Status returned from cfitsio is not zero for an unknown reason."
        );
        return (PyObject *)NULL;
    }

    result = Py_BuildValue("y#", compressed_values, buffer_size);
    free(compressed_values);
    return result;
}

// Size in bytes of the header at the start of an HCOMPRESS_1 stream: magic
// code (2), nx (4), ny (4), scale (4), sum of all pixels (8) and number of
// bit planes in each quadrant (3).
#define HCOMPRESS_HEADER_SIZE 25

static int hcompress_read_int(const unsigned char *buf)
{
    return (int)(((unsigned int)buf[0] << 24) | ((unsigned int)buf[1] << 16) |
                 ((unsigned int)buf[2] << 8) | (unsigned int)buf[3]);
}

static PyObject *decompress_hcompress_1_c(PyObject *self, PyObject *args)
{

    const unsigned char *str;
    long insize;
    char *dbytes;
    Py_ssize_t count;
    PyObject *result;

    int bytepix, nx, ny, scale, smooth;
    int na, stream_nx, stream_ny;
    int status = 0; // Important to initialize this to zero otherwise will fail silently

    unsigned char *compressed_values;
    int *decompressed_values_int;
    long long *decompressed_values_longlong;

    if (!PyArg_ParseTuple(args, "y#iiiii", &str, &count, &nx, &ny, &scale, &smooth, &bytepix)) {
        return NULL;
    }

    if (bytepix != 4 && bytepix != 8) {
        PyErr_SetString(PyExc_ValueError, "HCompress can only work with 4 or 8 byte integers.");
        return (PyObject *)NULL;
    }

    if (nx <= 0 || ny <= 0 || nx > INT_MAX / ny) {
        PyErr_SetString(PyExc_ValueError, "HCompress tile dimensions are invalid.");
        return (PyObject *)NULL;
    }

    // The compressed stream starts with a two byte magic code followed by the
    // dimensions of the image as big-endian 4 byte integers, which should
    // match the tile shape.
    if (count < HCOMPRESS_HEADER_SIZE || str[0] != 0xDD || str[1] != 0x99) {
        PyErr_SetString(PyExc_ValueError, "HCompress compressed data is truncated or corrupt.");
        return (PyObject *)NULL;
    }

    stream_nx = hcompress_read_int(str + 2);
    stream_ny = hcompress_read_int(str + 6);

    if (stream_nx != nx || stream_ny != ny) {
        PyErr_Format(
            PyExc_ValueError,
            "HCompress compressed data has dimensions (%d, %d) but expected (%d, %d).",
            stream_nx,
            stream_ny,
            nx,
            ny
        );
        return (PyObject *)NULL;
    }

    // Number of elements (not bytes) in the output buffer
    na = nx * ny;

    // On 32-bit platforms the size in bytes of a large tile does not fit in a
    // size_t, so we check this before computing it.
    if ((size_t)na > (size_t)PY_SSIZE_T_MAX / (size_t)bytepix) {
        return PyErr_NoMemory();
    }

    dbytes = malloc((size_t)na * (size_t)bytepix);

    if (dbytes == NULL) {
        return PyErr_NoMemory();
    }

    Py_BEGIN_ALLOW_THREADS

        compressed_values = (unsigned char *)str;
    insize = sizeof(compressed_values);

    if (bytepix == 4) {
        decompressed_values_int = (int *)dbytes;
        fits_hdecompress(
            compressed_values,
            insize,
            smooth,
            decompressed_values_int,
            na,
            &ny,
            &nx,
            &scale,
            &status
        );
    }
    else {
        decompressed_values_longlong = (long long *)dbytes;
        fits_hdecompress64(
            compressed_values,
            insize,
            smooth,
            decompressed_values_longlong,
            na,
            &ny,
            &nx,
            &scale,
            &status
        );
    }

    Py_END_ALLOW_THREADS

        if (PyErr_Occurred() != NULL)
    {
        // If an error condition inside the cfitsio function, the call inside
        // cfitsio should have called the ffpmsg function which sets the Python
        // exception, so we just return here to raise an error.
        free(dbytes);
        return (PyObject *)NULL;
    }

    if (status != 0) {
        PyErr_SetString(
            PyExc_ValueError, "Status returned from cfitsio is not zero for an unknown reason."
        );
        free(dbytes);
        return (PyObject *)NULL;
    }

    // cfitsio sets nx and ny to the values from the compressed stream, which
    // should be unchanged.
    if (nx != stream_nx || ny != stream_ny) {
        PyErr_SetString(
            PyExc_ValueError, "HCompress decompressed dimensions do not match the tile shape."
        );
        free(dbytes);
        return (PyObject *)NULL;
    }

    // fits_hdecompress[64] always returns 4 byte integers
    result = Py_BuildValue("y#", dbytes, (Py_ssize_t)na * 4);
    free(dbytes);
    return result;
}

static PyObject *quantize_float_c(PyObject *self, PyObject *args)
{

    const char *input_bytes;
    Py_ssize_t nbytes;
    PyObject *result;

    float *input_data;

    long row, nx, ny;
    int nullcheck;
    float in_null_value;
    float qlevel;
    int dither_method;

    int *quantized_data;
    char *quantized_bytes;
    double bscale, bzero;
    int iminval, imaxval;

    int status;

    Py_ssize_t output_length;

    if (!PyArg_ParseTuple(
            args,
            "y#lllidfi",
            &input_bytes,
            &nbytes,
            &row,
            &nx,
            &ny,
            &nullcheck,
            &in_null_value,
            &qlevel,
            &dither_method
        )) {
        return NULL;
    }

    Py_BEGIN_ALLOW_THREADS

        input_data = (float *)input_bytes;
    quantized_data = (int *)malloc(nx * ny * sizeof(int));

    status = fits_quantize_float(
        row,
        input_data,
        nx,
        ny,
        nullcheck,
        in_null_value,
        qlevel,
        dither_method,
        quantized_data,
        &bscale,
        &bzero,
        &iminval,
        &imaxval
    );

    quantized_bytes = (char *)quantized_data;

    output_length = nx * ny * sizeof(int);

    Py_END_ALLOW_THREADS

        result = Py_BuildValue(
            "y#iddii", quantized_bytes, output_length, status, bscale, bzero, iminval, imaxval
        );
    free(quantized_bytes);
    return result;
}

static PyObject *quantize_double_c(PyObject *self, PyObject *args)
{

    const char *input_bytes;
    Py_ssize_t nbytes;
    PyObject *result;

    double *input_data;

    long row, nx, ny;
    int nullcheck;
    double in_null_value;
    float qlevel;
    int dither_method;

    int *quantized_data;
    char *quantized_bytes;
    double bscale, bzero;
    int iminval, imaxval;

    int status;

    if (!PyArg_ParseTuple(
            args,
            "y#lllidfi",
            &input_bytes,
            &nbytes,
            &row,
            &nx,
            &ny,
            &nullcheck,
            &in_null_value,
            &qlevel,
            &dither_method
        )) {
        return NULL;
    }

    Py_BEGIN_ALLOW_THREADS

        input_data = (double *)input_bytes;
    quantized_data = (int *)malloc(nx * ny * sizeof(int));

    status = fits_quantize_double(
        row,
        input_data,
        nx,
        ny,
        nullcheck,
        in_null_value,
        qlevel,
        dither_method,
        quantized_data,
        &bscale,
        &bzero,
        &iminval,
        &imaxval
    );

    quantized_bytes = (char *)quantized_data;

    Py_END_ALLOW_THREADS

        result = Py_BuildValue(
            "y#iddii",
            quantized_bytes,
            nx * ny * sizeof(int),
            status,
            bscale,
            bzero,
            iminval,
            imaxval
        );
    free(quantized_bytes);
    return result;
}

static PyObject *unquantize_float_c(PyObject *self, PyObject *args)
{

    const char *input_bytes;
    Py_ssize_t nbytes;
    PyObject *result;

    long row, npix;
    int nullcheck;
    int tnull;
    float nullval;
    int dither_method;

    double bscale, bzero;
    int bytepix; // int size
    int status = 0;

    int *anynull;
    float *output_data;
    char *output_bytes;

    if (!PyArg_ParseTuple(
            args,
            "y#llddiiifi",
            &input_bytes,
            &nbytes,
            &row,
            &npix,
            &bscale,
            &bzero,
            &dither_method,
            &nullcheck,
            &tnull,
            &nullval,
            &bytepix
        )) {
        return NULL;
    }

    // TODO: add support, if needed, for nullcheck=1

    // The unquantize functions only exist for 1, 2 and 4 byte integers, and
    // any other value would leave the output buffer uninitialized.
    if (bytepix != 1 && bytepix != 2 && bytepix != 4) {
        PyErr_SetString(
            PyExc_ValueError, "Quantized data can only be stored as 1, 2 or 4 byte integers."
        );
        return (PyObject *)NULL;
    }

    // Make sure we do not read past the end of the input buffer.
    if (npix < 0 || npix > nbytes / bytepix) {
        PyErr_SetString(PyExc_ValueError, "Number of pixels does not match the input buffer.");
        return (PyObject *)NULL;
    }

    // On 32-bit platforms the size in bytes of the output may not fit in a
    // size_t even if the input does.
    if ((size_t)npix > (size_t)PY_SSIZE_T_MAX / sizeof(float)) {
        return PyErr_NoMemory();
    }

    anynull = (int *)calloc(npix > 0 ? npix : 1, sizeof(int));
    output_data = (float *)calloc(npix > 0 ? npix : 1, sizeof(float));

    if (anynull == NULL || output_data == NULL) {
        free(anynull);
        free(output_data);
        return PyErr_NoMemory();
    }

    Py_BEGIN_ALLOW_THREADS

        if (bytepix == 1)
    {
        status = unquantize_i1r4(
            row,
            (unsigned char *)input_bytes,
            npix,
            bscale,
            bzero,
            dither_method,
            nullcheck,
            (unsigned char)tnull,
            nullval,
            NULL,
            anynull,
            output_data,
            &status
        );
    }
    else if (bytepix == 2)
    {
        status = unquantize_i2r4(
            row,
            (short *)input_bytes,
            npix,
            bscale,
            bzero,
            dither_method,
            nullcheck,
            (short)tnull,
            nullval,
            NULL,
            anynull,
            output_data,
            &status
        );
    }
    else if (bytepix == 4)
    {
        status = unquantize_i4r4(
            row,
            (int *)input_bytes,
            npix,
            bscale,
            bzero,
            dither_method,
            nullcheck,
            (int)tnull,
            nullval,
            NULL,
            anynull,
            output_data,
            &status
        );
    }

    output_bytes = (char *)output_data;

    Py_END_ALLOW_THREADS

        if (status != 0)
    {
        free(output_bytes);
        free(anynull);
        PyErr_SetString(CfitsioException, "Failed to unquantize data.");
        return (PyObject *)NULL;
    }

    result = Py_BuildValue("y#", output_bytes, (Py_ssize_t)(npix * sizeof(float)));
    free(output_bytes);
    free(anynull);
    return result;
}

static PyObject *unquantize_double_c(PyObject *self, PyObject *args)
{

    const char *input_bytes;
    Py_ssize_t nbytes;
    PyObject *result;

    long row, npix;
    int nullcheck;
    int tnull;
    double nullval;
    int dither_method;

    double bscale, bzero;
    int bytepix; // int size
    int status = 0;

    int *anynull;
    double *output_data;
    char *output_bytes;

    if (!PyArg_ParseTuple(
            args,
            "y#llddiiidi",
            &input_bytes,
            &nbytes,
            &row,
            &npix,
            &bscale,
            &bzero,
            &dither_method,
            &nullcheck,
            &tnull,
            &nullval,
            &bytepix
        )) {
        return NULL;
    }

    // TODO: add support, if needed, for nullcheck=1

    // The unquantize functions only exist for 1, 2 and 4 byte integers, and
    // any other value would leave the output buffer uninitialized.
    if (bytepix != 1 && bytepix != 2 && bytepix != 4) {
        PyErr_SetString(
            PyExc_ValueError, "Quantized data can only be stored as 1, 2 or 4 byte integers."
        );
        return (PyObject *)NULL;
    }

    // Make sure we do not read past the end of the input buffer.
    if (npix < 0 || npix > nbytes / bytepix) {
        PyErr_SetString(PyExc_ValueError, "Number of pixels does not match the input buffer.");
        return (PyObject *)NULL;
    }

    // On 32-bit platforms the size in bytes of the output may not fit in a
    // size_t even if the input does.
    if ((size_t)npix > (size_t)PY_SSIZE_T_MAX / sizeof(double)) {
        return PyErr_NoMemory();
    }

    anynull = (int *)calloc(npix > 0 ? npix : 1, sizeof(int));
    output_data = (double *)calloc(npix > 0 ? npix : 1, sizeof(double));

    if (anynull == NULL || output_data == NULL) {
        free(anynull);
        free(output_data);
        return PyErr_NoMemory();
    }

    Py_BEGIN_ALLOW_THREADS

        if (bytepix == 1)
    {
        status = unquantize_i1r8(
            row,
            (unsigned char *)input_bytes,
            npix,
            bscale,
            bzero,
            dither_method,
            nullcheck,
            (unsigned char)tnull,
            nullval,
            NULL,
            anynull,
            output_data,
            &status
        );
    }
    else if (bytepix == 2)
    {
        status = unquantize_i2r8(
            row,
            (short *)input_bytes,
            npix,
            bscale,
            bzero,
            dither_method,
            nullcheck,
            (short)tnull,
            nullval,
            NULL,
            anynull,
            output_data,
            &status
        );
    }
    else if (bytepix == 4)
    {
        status = unquantize_i4r8(
            row,
            (int *)input_bytes,
            npix,
            bscale,
            bzero,
            dither_method,
            nullcheck,
            (int)tnull,
            nullval,
            NULL,
            anynull,
            output_data,
            &status
        );
    }

    output_bytes = (char *)output_data;

    Py_END_ALLOW_THREADS

        if (status != 0)
    {
        free(output_bytes);
        free(anynull);
        PyErr_SetString(CfitsioException, "Failed to unquantize data.");
        return (PyObject *)NULL;
    }

    result = Py_BuildValue("y#", output_bytes, (Py_ssize_t)(npix * sizeof(double)));
    free(output_bytes);
    free(anynull);
    return result;
}
