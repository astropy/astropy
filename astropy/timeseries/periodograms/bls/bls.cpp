// Licensed under a 3-clause BSD style license. See LICENSE.rst.

#include <algorithm>
#include <cfloat>
#include <climits>
#include <cmath>
#include <immintrin.h>
#include <new>
#include <vector>

namespace {

struct Peak {
    double power = -INFINITY;
    int start = 0;
    int width = 0;
};

struct Reciprocal {
    __m512d lo, hi;

    explicit Reciprocal(double divisor)
        : lo(_mm512_set1_pd(std::nextafter(1.0 / divisor, 0.0))),
          hi(_mm512_set1_pd(std::nextafter(1.0 / divisor, INFINITY)))
    {
    }
};

inline void add_bin(double *bins, int index, const double *point)
{
    double *bin = bins + 2 * index;
    _mm_storeu_pd(bin, _mm_add_pd(_mm_loadu_pd(bin), _mm_loadu_pd(point)));
}

void fold(int count, const double *time, const double *points, double period,
          double step, double *bins)
{
    const __m512d p = _mm512_set1_pd(period);
    const __m512d h = _mm512_set1_pd(step);
    const Reciprocal ip(period), ih(step);
    int i = 0;
    for (; i <= count - 8; i += 8) {
        __m512d t = _mm512_loadu_pd(time + i);
        // Use multiplication only when both reciprocal endpoints give the
        // same integer. Resolve boundary cases with the original divisions.
        __m512d orbit = _mm512_floor_pd(_mm512_mul_pd(t, ip.lo));
        __m512d upper = _mm512_floor_pd(_mm512_mul_pd(t, ip.hi));
        if (_mm512_cmp_pd_mask(orbit, upper, _CMP_NEQ_OQ)) {
            orbit = _mm512_floor_pd(_mm512_div_pd(t, p));
        }
        __m512d phase = _mm512_sub_pd(t, _mm512_mul_pd(orbit, p));
        __m256i index = _mm512_cvttpd_epi32(_mm512_mul_pd(phase, ih.lo));
        __m256i limit = _mm512_cvttpd_epi32(_mm512_mul_pd(phase, ih.hi));
        if (_mm256_cmpneq_epi32_mask(index, limit)) {
            index = _mm512_cvttpd_epi32(_mm512_div_pd(phase, h));
        }
        alignas(32) int offsets[8];
        _mm256_store_si256(reinterpret_cast<__m256i *>(offsets), index);

        // Equal phase bins must accumulate in the original observation order.
        for (int j = 0; j < 8; ++j) {
            add_bin(bins, offsets[j] + 1, points + 2 * (i + j));
        }
    }
    for (; i < count; ++i) {
        double phase = time[i] - period * std::floor(time[i] / period);
        add_bin(bins, static_cast<int>(phase / step) + 1, points + 2 * i);
    }
}

template <bool likelihood>
void scan(const double *prefix, int last, int width, double sum_y, double sum_w,
          Peak &best)
{
    const __m512d eps = _mm512_set1_pd(DBL_EPSILON);
    const __m512i even = _mm512_setr_epi64(0, 2, 4, 6, 8, 10, 12, 14);
    const __m512i odd = _mm512_setr_epi64(1, 3, 5, 7, 9, 11, 13, 15);
    for (int n = 0; n <= last; n += 8) {
        const double *a = prefix + 2 * n;
        const double *b = a + 2 * width;
        __m512d lo = _mm512_sub_pd(_mm512_loadu_pd(b), _mm512_loadu_pd(a));
        __m512d hi = _mm512_sub_pd(_mm512_loadu_pd(b + 8), _mm512_loadu_pd(a + 8));
        __m512d yi = _mm512_permutex2var_pd(lo, even, hi);
        __m512d wi = _mm512_permutex2var_pd(lo, odd, hi);
        __m512d yo = _mm512_sub_pd(_mm512_set1_pd(sum_y), yi);
        __m512d wo = _mm512_sub_pd(_mm512_set1_pd(sum_w), wi);
        __mmask8 ok = _mm512_cmp_pd_mask(wi, eps, _CMP_GE_OQ) &
                      _mm512_cmp_pd_mask(wo, eps, _CMP_GE_OQ);
        __m512d depth = _mm512_sub_pd(_mm512_maskz_div_pd(ok, yo, wo),
                                      _mm512_maskz_div_pd(ok, yi, wi));
        ok &= _mm512_cmp_pd_mask(depth, _mm512_setzero_pd(), _CMP_GE_OQ);
        __m512d score;
        if constexpr (likelihood) {
            score = _mm512_mul_pd(_mm512_mul_pd(_mm512_set1_pd(0.5), wi), depth);
            score = _mm512_mul_pd(score, depth);
        } else {
            __m512d one = _mm512_set1_pd(1.0);
            __m512d var = _mm512_add_pd(_mm512_maskz_div_pd(ok, one, wi),
                                        _mm512_maskz_div_pd(ok, one, wo));
            score = _mm512_maskz_div_pd(ok, depth, _mm512_sqrt_pd(var));
        }
        if (ok & _mm512_cmp_pd_mask(score, _mm512_set1_pd(best.power), _CMP_GT_OQ)) {
            alignas(64) double values[8];
            _mm512_store_pd(values, score);
            for (int j = 0; j < 8 && n + j <= last; ++j) {
                if ((ok & (1 << j)) && values[j] > best.power) {
                    best = {values[j], n + j, width};
                }
            }
        }
    }
}

}  // namespace

extern "C" int run_bls(
    int count, double *t, double *y, double *ivar, int n_periods, double *periods,
    int n_durations, double *durations, int oversample, int likelihood,
    double *power, double *depth, double *depth_err, double *duration,
    double *phase, double *snr, double *log_like)
try {
    if (count < 1 || count > INT_MAX / 2 || n_periods < 1 || n_durations < 1 ||
        oversample < 1) {
        return 1;
    }
    auto finite = [](double x) { return std::isfinite(x); };
    if (!std::all_of(periods, periods + n_periods, finite) ||
        !std::all_of(durations, durations + n_durations, finite)) {
        return 1;
    }
    auto [pmin, pmax] = std::minmax_element(periods, periods + n_periods);
    auto [dmin, dmax] = std::minmax_element(durations, durations + n_durations);
    if (*pmin < DBL_EPSILON || *dmin < DBL_EPSILON || *dmax > *pmin) {
        return 2;
    }
    const double step = *dmin / oversample;
    const double size = std::ceil(*pmax / step) + oversample;
    if (!(size < INT_MAX / 2 - 8)) {
        return -1;
    }
    std::vector<int> widths(n_durations);
    for (int k = 0; k < n_durations; ++k) {
        widths[k] = static_cast<int>(std::round(durations[k] / step));
    }

    const double t0 = *std::min_element(t, t + count);
    std::vector<double> time(count), points(2 * count);
    double sum_y = 0.0, sum_w = 0.0;
    for (int i = 0; i < count; ++i) {
        time[i] = t[i] - t0;
        if (!std::isfinite(time[i]) || time[i] > 0x1p48 * step) {
            return 1;
        }
        points[2 * i] = y[i] * ivar[i];
        points[2 * i + 1] = ivar[i];
        sum_y += points[2 * i];
        sum_w += ivar[i];
    }

    // Seven spare bins let the final vector load cross the last legal window.
    std::vector<double> buffer(2 * (static_cast<int>(size) + 8));
    double *bins = buffer.data();
    for (int k = 0; k < n_periods; ++k) {
        double p = periods[k];
        int length = static_cast<int>(std::ceil(p / step)) + oversample;
        std::fill_n(bins, 2 * (length + 8), 0.0);
        fold(count, time.data(), points.data(), p, step, bins);

        // Match bls.c's wrap offset, including its final empty bin.
        for (int j = 0; j < oversample; ++j) {
            int target = length - oversample + j;
            _mm_storeu_pd(bins + 2 * target, _mm_loadu_pd(bins + 2 * (j + 1)));
        }
        __m128d sum = _mm_setzero_pd();
        for (int j = 1; j <= length; ++j) {
            sum = _mm_add_pd(sum, _mm_loadu_pd(bins + 2 * j));
            _mm_storeu_pd(bins + 2 * j, sum);
        }

        Peak best;
        for (int width : widths) {
            if (likelihood) {
                scan<true>(bins, length - width, width, sum_y, sum_w, best);
            } else {
                scan<false>(bins, length - width, width, sum_y, sum_w, best);
            }
        }
        power[k] = best.power;
        if (!best.width) {
            depth[k] = depth_err[k] = duration[k] = phase[k] = snr[k] = log_like[k] = NAN;
            continue;
        }
        int a = 2 * best.start;
        int b = a + 2 * best.width;
        double yi = bins[b] - bins[a];
        double wi = bins[b + 1] - bins[a + 1];
        double wo = sum_w - wi;
        depth[k] = (sum_y - yi) / wo - yi / wi;
        depth_err[k] = std::sqrt(1.0 / wi + 1.0 / wo);
        snr[k] = depth[k] / depth_err[k];
        log_like[k] = 0.5 * wi * depth[k] * depth[k];
        duration[k] = best.width * step;
        phase[k] = std::fmod(best.start * step + 0.5 * duration[k] + t0, p);
    }
    return 0;
} catch (const std::bad_alloc &) {
    return -1;
}
