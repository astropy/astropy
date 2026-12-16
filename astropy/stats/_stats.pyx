#cython: language_level=3
cimport cython
cimport numpy as np
import numpy as np
from libc cimport math

np.import_array()

ctypedef fused dtype:
    np.uint8_t
    np.uint16_t
    np.uint32_t
    np.uint64_t
    np.int8_t
    np.int16_t
    np.int32_t
    np.int64_t
    np.float32_t
    np.float64_t
    np.longdouble_t


@cython.boundscheck(False)
@cython.nonecheck(False)
@cython.wraparound(False)
@cython.cdivision(True)
cpdef double ks_2samp(dtype[:] data1, dtype[:] data2):
    cdef:
        size_t i = 0, j = 0, n1 = data1.shape[0], n2 = data2.shape[0]
        dtype d1i, d2j
        double d = 0, mind = 0, maxd = 0, inv_n1 = 1. / n1, inv_n2 = 1. / n2
    while i < n1 and j < n2:
        d1i = data1[i]
        d2j = data2[j]
        if d1i <= d2j:
            while i < n1 and data1[i] == d1i:
                d += inv_n1
                i += 1
        if d1i >= d2j:
            while j < n2 and data2[j] == d2j:
                d -= inv_n2
                j += 1
        mind = min(mind, d)
        maxd = max(maxd, d)
    return maxd - mind


@cython.boundscheck(False)
@cython.nonecheck(False)
@cython.wraparound(False)
@cython.cdivision(True)
def _bayesian_blocks_events(
    const double[::1] block_length,
    const double[::1] x,
    double ncp_prior,
):
    cdef:
        Py_ssize_t N = x.shape[0]
        Py_ssize_t R, i, i_max
        double bl_R1, n_sum, fit, best_val, val
        np.ndarray[np.float64_t, ndim=1] best_arr = np.empty(N, dtype=np.float64)
        np.ndarray[np.intp_t, ndim=1] last_arr = np.empty(N, dtype=np.intp)
        double[::1] best = best_arr
        Py_ssize_t[::1] last = last_arr

    with nogil:
        for R in range(N):
            bl_R1 = block_length[R + 1]
            n_sum = x[R]
            if n_sum > 0.0:
                fit = n_sum * math.log(n_sum / (block_length[R] - bl_R1))
            else:
                fit = 0.0
            best_val = fit - ncp_prior
            if R > 0:
                best_val += best[R - 1]
            i_max = R

            for i in range(R - 1, 0, -1):
                n_sum += x[i]
                if n_sum > 0.0:
                    fit = n_sum * math.log(n_sum / (block_length[i] - bl_R1))
                else:
                    fit = 0.0
                val = fit - ncp_prior + best[i - 1]
                if val >= best_val:
                    best_val = val
                    i_max = i

            if R > 0:
                n_sum += x[0]
                if n_sum > 0.0:
                    fit = n_sum * math.log(n_sum / (block_length[0] - bl_R1))
                else:
                    fit = 0.0
                val = fit - ncp_prior
                if val >= best_val:
                    best_val = val
                    i_max = 0

            best[R] = best_val
            last[R] = i_max

    return last_arr


@cython.boundscheck(False)
@cython.nonecheck(False)
@cython.wraparound(False)
@cython.cdivision(True)
def _bayesian_blocks_measures(
    const double[::1] ak_raw,
    const double[::1] bk_raw,
    double ncp_prior,
):
    cdef:
        Py_ssize_t N = ak_raw.shape[0]
        Py_ssize_t R, i, i_max
        double a_sum, b_sum, fit, best_val, val
        np.ndarray[np.float64_t, ndim=1] best_arr = np.empty(N, dtype=np.float64)
        np.ndarray[np.intp_t, ndim=1] last_arr = np.empty(N, dtype=np.intp)
        double[::1] best = best_arr
        Py_ssize_t[::1] last = last_arr

    with nogil:
        for R in range(N):
            a_sum = ak_raw[R]
            b_sum = bk_raw[R]
            fit = (b_sum * b_sum) / (2.0 * a_sum)
            best_val = fit - ncp_prior
            if R > 0:
                best_val += best[R - 1]
            i_max = R

            for i in range(R - 1, 0, -1):
                a_sum += ak_raw[i]
                b_sum += bk_raw[i]
                fit = (b_sum * b_sum) / (2.0 * a_sum)
                val = fit - ncp_prior + best[i - 1]
                if val >= best_val:
                    best_val = val
                    i_max = i

            if R > 0:
                a_sum += ak_raw[0]
                b_sum += bk_raw[0]
                fit = (b_sum * b_sum) / (2.0 * a_sum)
                val = fit - ncp_prior
                if val >= best_val:
                    best_val = val
                    i_max = 0

            best[R] = best_val
            last[R] = i_max

    return last_arr


@cython.boundscheck(False)
@cython.nonecheck(False)
@cython.wraparound(False)
@cython.cdivision(True)
def _bayesian_blocks_regular_events(
    const double[::1] block_length,
    const double[::1] x,
    double dt,
    double ncp_prior,
):
    cdef:
        Py_ssize_t N = x.shape[0]
        Py_ssize_t R, i, i_max
        double bl_R1, n_sum, M_k, N_over_M, one_m_NM, fit, best_val, val
        double warn_thresh = 1.0 + 1e-8
        bint warn_flag = False
        np.ndarray[np.float64_t, ndim=1] best_arr = np.empty(N, dtype=np.float64)
        np.ndarray[np.intp_t, ndim=1] last_arr = np.empty(N, dtype=np.intp)
        double[::1] best = best_arr
        Py_ssize_t[::1] last = last_arr

    with nogil:
        for R in range(N):
            bl_R1 = block_length[R + 1]
            n_sum = x[R]
            M_k = (block_length[R] - bl_R1) / dt
            N_over_M = n_sum / M_k
            if N_over_M > warn_thresh:
                warn_flag = True
            fit = 0.0
            if N_over_M > 0.0:
                fit += n_sum * math.log(N_over_M)
            one_m_NM = 1.0 - N_over_M
            if one_m_NM > 0.0:
                fit += (M_k - n_sum) * math.log(one_m_NM)
            best_val = fit - ncp_prior
            if R > 0:
                best_val += best[R - 1]
            i_max = R

            for i in range(R - 1, 0, -1):
                n_sum += x[i]
                M_k = (block_length[i] - bl_R1) / dt
                N_over_M = n_sum / M_k
                if N_over_M > warn_thresh:
                    warn_flag = True
                fit = 0.0
                if N_over_M > 0.0:
                    fit += n_sum * math.log(N_over_M)
                one_m_NM = 1.0 - N_over_M
                if one_m_NM > 0.0:
                    fit += (M_k - n_sum) * math.log(one_m_NM)
                val = fit - ncp_prior + best[i - 1]
                if val >= best_val:
                    best_val = val
                    i_max = i

            if R > 0:
                n_sum += x[0]
                M_k = (block_length[0] - bl_R1) / dt
                N_over_M = n_sum / M_k
                if N_over_M > warn_thresh:
                    warn_flag = True
                fit = 0.0
                if N_over_M > 0.0:
                    fit += n_sum * math.log(N_over_M)
                one_m_NM = 1.0 - N_over_M
                if one_m_NM > 0.0:
                    fit += (M_k - n_sum) * math.log(one_m_NM)
                val = fit - ncp_prior
                if val >= best_val:
                    best_val = val
                    i_max = 0

            best[R] = best_val
            last[R] = i_max

    return last_arr, warn_flag
