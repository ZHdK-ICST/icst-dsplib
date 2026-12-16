/**
 * @file BlkDsp.h
 * @brief Block-oriented signal processing library (`BlkDsp`) and fixed-length circular buffer (`CircBuffer`).
 *
 * Uses single-precision `float` by default for efficiency. Recommended range of non-zero
 * absolute values: `sqrt(FLT_MIN) .. 1/sqrt(FLT_MIN)` (roughly `1e-18 .. 1e18`).
 * All `size` parameters must be `> 0` unless noted otherwise.
 *
 * This code is part of the ICST DSP Library. It is released under the
 * 2-clause BSD license.
 * Copyright (c) 2008-2010, Zurich University of the Arts, Beat Frei.
 * Copyright (c) 2011-2026, Zurich University of the Arts, Stefano Papetti.
 * All rights reserved.
 */

#ifndef _ICST_DSPLIB_BLKDSP_INCLUDED
#define _ICST_DSPLIB_BLKDSP_INCLUDED

namespace icstdsp {		// begin library specific namespace

/**
 * @brief Static collection of block-oriented DSP routines: transforms, signals/windows,
 *        real/complex vector ops, matrix ops, filters, system analysis, statistics, storage, and SSE helpers.
 */
class BlkDsp
{
public:
/** @name Transforms
 *  All `fft`, `ifft`, `realfft`, `realifft`, `realsymfft`, `realsymifft`, `dct`, `idct`,
 *  `dst`, `idst`, `hwt`, and `ihwt` sizes must be a power of 2 greater than 1.
 *  - `fft` / `ifft`: `d[2*size] = {re[0], im[0], ..., re[size-1], im[size-1]}`.
 *  - `realfft` / `realifft`: time domain `{re[0], ..., re[size-1]}`,
 *    frequency domain (lower half) `{re[0], re[size/2], re[1], im[1], ..., re[size/2-1], im[size/2-1]}`.
 *  - `realsymfft` / `realsymifft`: lower half `d[0..size] = {re[0], re[1], ..., re[size]}`.
 *  - `dct` / `idct` / `dst` / `idst`: `d[0..size-1] = {re[0], ..., re[size-1]}`.
 *  - `hwt` / `ihwt`: transform domain `{{re00}, {re10}, {re20, re21}, ..., {reN0, ..., reN_{size/2-1}}}`.
 *  @{
 */

/** @brief Complex forward FFT in place (`float`). @param[in,out] d Complex array `d[2*size]`. @param[in] size Power of 2 `> 1`. @note IPP speedup typically `> 4x`. */
static void fft(float* d, int size);
/** @brief Complex forward FFT in place (`double`). @param[in,out] d Complex array `d[2*size]`. @param[in] size Power of 2 `> 1`. @note IPP speedup typically `> 2x`. */
static void fft(double* d, int size);
/** @brief Complex inverse FFT in place (`float`). @param[in,out] d Complex array `d[2*size]`. @param[in] size Power of 2 `> 1`. @note IPP speedup typically `> 4x`. */
static void ifft(float* d, int size);
/** @brief Complex inverse FFT in place (`double`). @param[in,out] d Complex array `d[2*size]`. @param[in] size Power of 2 `> 1`. @note IPP speedup typically `> 2x`. */
static void ifft(double* d, int size);
/** @brief Real-to-half-spectrum forward FFT in place (`float`). @param[in,out] d Real input `d[size]` -> packed lower-half spectrum `{re[0], re[size/2], re[1], im[1], ...}`. @param[in] size Power of 2 `> 1`. @note IPP speedup typically `> 4x`. */
static void realfft(float* d, int size);
/** @brief Real-to-half-spectrum forward FFT in place (`double`). @param[in,out] d Real input `d[size]` -> packed lower-half spectrum `{re[0], re[size/2], re[1], im[1], ...}`. @param[in] size Power of 2 `> 1`. @note IPP speedup typically `> 2x`. */
static void realfft(double* d, int size);
/** @brief Half-spectrum-to-real inverse FFT in place (`float`). @param[in,out] d Packed lower-half spectrum `d[size]` -> real output. @param[in] size Power of 2 `> 1`. @note IPP speedup typically `> 4x`. */
static void realifft(float* d, int size);
/** @brief Half-spectrum-to-real inverse FFT in place (`double`). @param[in,out] d Packed lower-half spectrum `d[size]` -> real output. @param[in] size Power of 2 `> 1`. @note IPP speedup typically `> 2x`. */
static void realifft(double* d, int size);
/** @brief Forward FFT of symmetric real lower-half data (`float`). @param[in,out] d Lower-half array `d[0..size]`. @param[in] size Power of 2 `> 1`. */
static void realsymfft(float* d, int size);
/** @brief Forward FFT of symmetric real lower-half data (`double`). @param[in,out] d Lower-half array `d[0..size]`. @param[in] size Power of 2 `> 1`. */
static void realsymfft(double* d, int size);
/** @brief Inverse FFT to symmetric real lower-half data (`float`). @param[in,out] d Lower-half spectrum `d[0..size]`. @param[in] size Power of 2 `> 1`. */
static void realsymifft(float* d, int size);
/** @brief Inverse FFT to symmetric real lower-half data (`double`). @param[in,out] d Lower-half spectrum `d[0..size]`. @param[in] size Power of 2 `> 1`. */
static void realsymifft(double* d, int size);
/** @brief Forward DCT type 2 in place (`float`). @param[in,out] d Array `d[size]`. @param[in] size Power of 2 `> 1`. @note IPP speedup typically `> 2x`. */
static void dct(float* d, int size);
/** @brief Forward DCT type 2 in place (`double`). @param[in,out] d Array `d[size]`. @param[in] size Power of 2 `> 1`. */
static void dct(double* d, int size);
/** @brief Inverse DCT type 2 (= DCT type 3) in place (`float`). @param[in,out] d Array `d[size]`. @param[in] size Power of 2 `> 1`. @note IPP speedup typically `> 2x`. */
static void idct(float* d, int size);
/** @brief Inverse DCT type 2 (= DCT type 3) in place (`double`). @param[in,out] d Array `d[size]`. @param[in] size Power of 2 `> 1`. */
static void idct(double* d, int size);
/** @brief Forward DST type 2 in place (`float`). @param[in,out] d Array `d[size]`. @param[in] size Power of 2 `> 1`. */
static void dst(float* d, int size);
/** @brief Forward DST type 2 in place (`double`). @param[in,out] d Array `d[size]`. @param[in] size Power of 2 `> 1`. */
static void dst(double* d, int size);
/** @brief Inverse DST type 2 in place (`float`). @param[in,out] d Array `d[size]`. @param[in] size Power of 2 `> 1`. */
static void idst(float* d, int size);
/** @brief Inverse DST type 2 in place (`double`). @param[in,out] d Array `d[size]`. @param[in] size Power of 2 `> 1`. */
static void idst(double* d, int size);
/**
 * @brief Computes the @p k-th DFT bin of an arbitrary-size real signal via the Goertzel algorithm.
 * @param[in] d    Real input `d[0..size-1]`.
 * @param[in] size Signal length (arbitrary `>= 1`).
 * @param[in] k    Bin index.
 * @return Complex bin `{re_k, im_k}`.
 */
static cpx goertzel(float* d, int size, int k);
/** @brief Forward Haar wavelet transform in place. @param[in,out] d Array `d[size]`. @param[in] size Power of 2 `> 1`. */
static void hwt(float* d, int size);
/** @brief Inverse Haar wavelet transform in place. @param[in,out] d Array `d[size]`. @param[in] size Power of 2 `> 1`. */
static void ihwt(float* d, int size);

/** @} */

/** @name Signals and Window Functions
 *  All windows are symmetric (`d[0] = d[size-1]`) and all signals include the endpoint.
 *  Periodic versions are obtained by generating `size + 1` points and discarding the last element.
 *  @{
 */

/** @brief Generates a linear ramp from @p start (`d[0]`) to @p end (`d[size-1]`). @param[out] d Output `d[size]`. @param[in] size Length. @param[in] start Start value. @param[in] end End value. @note Much faster with @p d 16-byte aligned. */
static void linear(	float* d, int size,
					float start, float end);
/** @brief Generates an asymptotic exponential segment. @param[out] d Output `d[size]`. @param[in] size Length. @param[in] start Value at `d[0]`. @param[in] end Value at `d[size-1]`. @param[in] time Time constant as a fraction of @p size. */
static void exponential(float* d, int size,
						float start, float end,
						float time );
/** @brief Generates logarithmically spaced values from @p start to @p end. @param[out] d Output `d[size]`. @param[in] size Length. @param[in] start Value at `d[0]`. @param[in] end Value at `d[size-1]`. */
static void logspace(float* d, int size,
					 float start, float end);
/**
 * @brief Generates a sine wave.
 * @param[out] d       Output `d[size]`.
 * @param[in]  size    Length.
 * @param[in]  periods Number of periods across the segment.
 * @param[in]  phase   Phase shift as a fraction of a period (default: `0`).
 * @param[in]  center  If `true`, @p phase is relative to center; if `false`, relative to `d[0]` (default: `false`).
 * @return Instantaneous phase of `d[size-1]` (if `size > 1`) or hypothetical `d[1]` (if `size == 1`).
 */
static float sine(	float* d, int size,
					float periods,
					float phase=0,
					bool center=false);
/**
 * @brief Generates a counter-clockwise rotating complex phasor (`phase = 0` gives `1 + 0j` at reference point).
 * @param[out] d       Interleaved complex output `d[2*size]`.
 * @param[in]  size    Number of complex samples.
 * @param[in]  periods Number of periods.
 * @param[in]  phase   Phase shift as a fraction of a period (default: `0`).
 * @param[in]  center  If `true`, @p phase is relative to center; if `false`, relative to `d[0]` (default: `false`).
 * @return Instantaneous phase of `d[size-1]` (if `size > 1`) or hypothetical `d[1]` (if `size == 1`).
 */
static float cpxphasor(float* d, int size,
					float periods, float phase=0,
					bool center=false);
/**
 * @brief Generates a linear-frequency sine chirp.
 * @param[out] d       Output `d[size]`.
 * @param[in]  size    Length.
 * @param[in]  startpd Instantaneous periods per segment at `d[0]`.
 * @param[in]  endpd   Instantaneous periods per segment at `d[size-1]`.
 * @param[in]  phase   Phase shift as a fraction of a period (default: `0`).
 * @return Instantaneous phase of `d[size-1]` (if `size > 1`) or hypothetical `d[1]` (if `size == 1`).
 */
static float chirp(	float* d, int size,
					float startpd, float endpd,
					float phase=0);
/**
 * @brief Generates an exponential-frequency sine chirp.
 * @param[out] d       Output `d[size]`.
 * @param[in]  size    Length.
 * @param[in]  startpd Instantaneous periods per segment at `d[0]`.
 * @param[in]  endpd   Instantaneous periods per segment at `d[size-1]`.
 * @param[in]  phase   Phase shift as a fraction of a period (default: `0`).
 * @return Instantaneous phase of `d[size-1]` (if `size > 1`) or hypothetical `d[1]` (if `size == 1`).
 * @note Absolute error `< 1.1e-6` (continuous error adding low-order harmonics, no noise).
 */
static float expchirp(float* d, int size,
					float startpd, float endpd,
					float phase=0);
/**
 * @brief Generates a sawtooth / triangle wave (`phase = 0` yields `0` at reference point).
 * @param[out] d        Output `d[size]`.
 * @param[in]  size     Length.
 * @param[in]  periods  Number of periods.
 * @param[in]  symmetry Shape: `0` falling saw, `0.5` triangle, `1.0f` rising saw (default: `1.0f`).
 * @param[in]  phase    Phase shift as a fraction of a period (default: `0`).
 * @param[in]  center   If `true`, @p phase is relative to center (default: `false`).
 * @return Instantaneous phase of `d[size-1]` (if `size > 1`) or hypothetical `d[1]` (if `size == 1`).
 */
static float saw(	float* d, int size,
					float periods,
					float symmetry=1.0f,
					float phase=0,
					bool center=false);
/**
 * @brief Generates uniformly distributed noise in `[-1, 1]`.
 * @param[out] d    Output `d[size]`.
 * @param[in]  size Length.
 * @note SSE version uses an MWC generator (period ~`2^63`); non-SSE uses a 32-bit LCG.
 */
static void unoise(float* d, int size);
/** @brief Generates exponentially distributed noise with variance `1`. @param[out] d Output `d[size]`. @param[in] size Length. */
static void enoise(float* d, int size);
/** @brief Generates standard Cauchy-distributed noise. @param[out] d Output `d[size]`. @param[in] size Length. */
static void cnoise(float* d, int size);
/**
 * @brief Generates Gaussian noise with variance `1`.
 * @param[out] d        Output `d[size]`.
 * @param[in]  size     Length.
 * @param[in]  apxorder Approximation order (default: `10`).
 * @note Set `apxorder = 2` to generate triangular PDF (TPDF) noise suitable for audio dithering.
 */
static void gnoise(float* d, int size,
					int apxorder=10);
/** @brief Generates a symmetric sinc window. @param[out] d Output `d[size]`. @param[in] size Length. @param[in] periods Number of periods. */
static void sinc(float* d, int size, double periods);
/** @brief Generates a symmetric triangular window. @param[out] d Output `d[size]`. @param[in] size Length. */
static void triangle(float* d, int size);
/** @brief Generates a symmetric Hann (raised cosine) window. @param[out] d Output `d[size]`. @param[in] size Length. */
static void hann(float* d, int size);
/** @brief Generates a symmetric Hamming window. @param[out] d Output `d[size]`. @param[in] size Length. */
static void hamming(float* d, int size);
/** @brief Generates a symmetric Blackman window. @param[out] d Output `d[size]`. @param[in] size Length. */
static void blackman(float* d, int size);
/** @brief Generates a 3-term Blackman-Harris window (-67 dB sidelobe). @param[out] d Output `d[size]`. @param[in] size Length. */
static void bhw3(float* d, int size);
/** @brief Generates a 4-term Blackman-Harris window (-92 dB sidelobe). @param[out] d Output `d[size]`. @param[in] size Length. */
static void bhw4(float* d, int size);
/** @brief Generates a 5-term flat-top window. @param[out] d Output `d[size]`. @param[in] size Length. */
static void flattop(float* d, int size);
/** @brief Generates a symmetric Gaussian window. @param[out] d Output `d[size]`. @param[in] size Length. @param[in] sigma Width parameter. */
static void gauss(float* d, int size, double sigma);
/** @brief Generates a symmetric Kaiser window. @param[out] d Output `d[size]`. @param[in] size Length. @param[in] alpha Width parameter. */
static void kaiser(float* d, int size,double alpha);

/** @} */

/** @name Elementary Real Array Operations
 *  @{
 */

/** @brief Returns the sum of `d[0..size-1]`. @param[in] d Input `d[size]`. @param[in] size Length. @return Sum. @note Faster with @p d aligned. */
static float sum(float* d, int size);
/** @brief Returns the signal energy `<d, d>`. @param[in] d Input `d[size]`. @param[in] size Length. @return Energy. @note Faster with @p d aligned. */
static float energy(float* d, int size);
/** @brief Returns the signal power `<d, d> / size`. @param[in] d Input `d[size]`. @param[in] size Length. @return Power. @note Faster with @p d aligned. */
static float power(float* d, int size);
/** @brief Returns the RMS value `sqrt(<d, d> / size)`. @param[in] d Input `d[size]`. @param[in] size Length. @return RMS value. @note Faster with @p d aligned. */
static float rms(float* d, int size);
/** @brief Returns the L2 norm `sqrt(<d, d>)`. @param[in] d Input `d[size]`. @param[in] size Length. @return L2 norm. @note Faster with @p d aligned. */
static float norm(float* d, int size);
/** @brief Returns the index of the maximum element in `d[0..size-1]`. @param[in] d Input `d[size]`. @param[in] size Length. @return Index of max. */
static int maxi(float* d, int size);
/** @brief Returns the index of the minimum element in `d[0..size-1]`. @param[in] d Input `d[size]`. @param[in] size Length. @return Index of min. */
static int mini(float* d, int size);
/** @brief Returns the index maximizing `|d[i] - r|`. @param[in] d Input `d[size]`. @param[in] r Reference value. @param[in] size Length. @return Index. */
static int farthesti(float* d, float r, int size);
/** @brief Returns the index minimizing `|d[i] - r|`. @param[in] d Input `d[size]`. @param[in] r Reference value. @param[in] size Length. @return Index. @note Use mtabinv() for monotonic arrays. */
static int nearesti(float* d, float r, int size);
/** @brief Normalizes `d[size]` in place to L2 norm = `1`. @param[in,out] d Array `d[size]`. @param[in] size Length. @return Applied scale factor (`1.0f` and unchanged @p d if signal has zero energy). @note Faster with @p d aligned. */
static float normalize(float* d, int size);
/** @brief Fast element-wise absolute value `|d| -> d`. @param[in,out] d Array `d[size]`. @param[in] size Length. @note Faster with @p d aligned. */
static void abs(float* d, int size);
/** @brief Fast element-wise sign `sgn(d) -> d`. @param[in,out] d Array `d[size]`. @param[in] size Length. @note Outputs `1` for `>= 0` and `-1` for `< 0` (never `0`). Faster with @p d aligned. */
static void sgn(float* d, int size);
/** @brief Fast element-wise reciprocal `1/d -> d`. @param[in,out] d Array `d[size]`. @param[in] size Length. */
static void finv(float* d, int size);
/** @brief Fast element-wise square root `sqrt(d) -> d`. @param[in,out] d Array `d[size]`. @param[in] size Length. */
static void fsqrt(float* d, int size);
/** @brief Fast element-wise cosine `cos(d) -> d`. @param[in,out] d Array `d[size]`. @param[in] size Length. @note Absolute error `< 1e-6` for `|d| < 2*pi` (argument-precision noise grows linearly with `|d|`). Slightly faster with @p d aligned. */
static void fcos(float* d, int size);
/** @brief Fast element-wise sine `sin(d) -> d`. @param[in,out] d Array `d[size]`. @param[in] size Length. @note Absolute error `< 1.1e-6` for `|d| < 2*pi`; slightly slower than fcos(). Slightly faster with @p d aligned. */
static void fsin(float* d, int size);
/** @brief Fast element-wise natural logarithm `ln|d| -> d`. @param[in,out] d Array `d[size]`. @param[in] size Length. @note Absolute approximation error `< 4e-7` (smooth, no noise). Slightly faster with @p d aligned. */
static void logabs(float* d, int size);
/** @brief Fast element-wise exponential `exp(d) -> d`. @param[in,out] d Array `d[size]`. @param[in] size Length. @note Relative approximation error `< 3e-7` (smooth, no noise). Slightly faster with @p d aligned. */
static void fexp(float* d, int size);
/** @brief Reverses the element order of `d[size]` in place. @param[in,out] d Array `d[size]`. @param[in] size Length. */
static void reverse(float* d, int size);
/** @brief Computes the cumulative sum of `d[size]` in place (single-block processing). @param[in,out] d Array `d[size]`. @param[in] size Length. */
static void cumsum(float* d, int size);
/** @brief Differentiates `d[size]` in place, normalized so `linear(0..1)` yields `1` (single-block). @param[in,out] d Array `d[size]`. @param[in] size Length. */
static void diff(float* d, int size);
/**
 * @brief Integrates `d[size]` in place, normalized so constant `1` yields `0..1` (single-block).
 * @param[in,out] d     Array `d[size]`.
 * @param[in]     size  Length.
 * @param[in]     lf    If `true`, enables extra precision for low-frequency signals (default: `false`).
 * @param[in]     dprev Sample `d[-1]` (required if `lf == true`; default: `0`).
 * @param[in]     dnext Sample `d[size]` (required if `lf == true`; default: `0`).
 */
static void integrate(float* d,
						int size,
						bool lf=false,
						float dprev=0,
						float dnext=0);
/** @brief Fills `d[size]` with constant @p c. @param[out] d Output `d[size]`. @param[in] c Fill value. @param[in] size Length. @note Much faster with @p d aligned. */
static void set(float* d, float c, int size);
/** @brief Prunes small elements: if `|d[n]| <= lim`, sets `d[n] = sign(d[n]) * rep`. @param[in,out] d Array `d[size]`. @param[in] lim Threshold. @param[in] rep Replacement magnitude. @param[in] size Length. @note Much faster with @p d aligned. */
static void prune(float* d, float lim, float rep,
					int size);
/** @brief Clamps every element of `d[size]` to `[lo, hi]`. @param[in,out] d Array `d[size]`. @param[in] size Length. @param[in] hi Upper bound. @param[in] lo Lower bound. @note Faster with @p d aligned. */
static void limit(float* d, int size,
				  float hi, float lo);
/** @brief Copies `r[size]` into `d[size]` (buffers may overlap). @param[out] d Destination `d[size]`. @param[in] r Source `r[size]`. @param[in] size Length. */
static void copy(float* d, float* r, int size);
/** @brief Swaps contents of `d[size]` and `r[size]`. @param[in,out] d Array 1. @param[in,out] r Array 2. @param[in] size Length. @note Faster with both aligned. */
static void swap(float* d, float* r, int size);
/** @brief Element-wise maximum `max(d, r) -> d`. @param[in,out] d Array `d[size]`. @param[in] r Array `r[size]`. @param[in] size Length. @note Faster with both aligned. */
static void max(float* d, float* r, int size);
/** @brief Element-wise minimum `min(d, r) -> d`. @param[in,out] d Array `d[size]`. @param[in] r Array `r[size]`. @param[in] size Length. @note Faster with both aligned. */
static void min(float* d, float* r, int size);
/** @brief Element-wise scalar addition `d + c -> d`. @param[in,out] d Array `d[size]`. @param[in] c Constant. @param[in] size Length. @note Faster with @p d aligned. */
static void add(float* d, float c, int size);
/** @brief Element-wise vector addition `d + r -> d`. @param[in,out] d Array `d[size]`. @param[in] r Array `r[size]`. @param[in] size Length. @note Faster with both aligned. */
static void add(float* d, float* r, int size);
/** @brief Element-wise scalar subtraction `d - c -> d`. @param[in,out] d Array `d[size]`. @param[in] c Constant. @param[in] size Length. @note Faster with @p d aligned. */
static void sub(float* d, float c, int size);
/** @brief Element-wise vector subtraction `d - r -> d`. @param[in,out] d Array `d[size]`. @param[in] r Array `r[size]`. @param[in] size Length. @note Faster with both aligned. */
static void sub(float* d, float* r, int size);
/** @brief Element-wise scalar multiplication `c * d -> d`. @param[in,out] d Array `d[size]`. @param[in] c Constant. @param[in] size Length. @note Faster with @p d aligned. */
static void mul(float* d, float c, int size);
/** @brief Element-wise vector multiplication `d * r -> d`. @param[in,out] d Array `d[size]`. @param[in] r Array `r[size]`. @param[in] size Length. @note Faster with both aligned. */
static void mul(float* d, float* r, int size);
/** @brief Multiply-accumulate `d + c * r -> d`. @param[in,out] d Accumulator `d[size]`. @param[in] r Input `r[size]`. @param[in] c Scale factor. @param[in] size Length. @note Faster with both aligned. */
static void mac(float* d, float* r,
					float c, int size);
/** @brief Returns the dot product `<d, r>`. @param[in] d Array `d[size]`. @param[in] r Array `r[size]`. @param[in] size Length. @return Dot product. @note Faster with both aligned. */
static float dotp(float* d, float* r, int size);
/** @brief Returns the squared Euclidean distance between `d` and `r`. @param[in] d Array `d[size]`. @param[in] r Array `r[size]`. @param[in] size Length. @return Squared distance. @note Faster with both aligned. */
static float sdist(float* d, float* r, int size);
/**
 * @brief Direct linear convolution of `d[0..dsize-1]` and `r[0..rsize-1]` into `d[0..dsize+rsize-2]`.
 * @param[in,out] d     Input `d[0..dsize-1]`, allocated for `dsize + rsize - 1` floats.
 * @param[in]     r     Input `r[0..rsize-1]`.
 * @param[in]     dsize Length of @p d.
 * @param[in]     rsize Length of @p r.
 * @note Faster with @p r aligned and `dsize > rsize`.
 */
static void conv(	float* d,
					float* r,
					int dsize,
					int rsize	);
/**
 * @brief FFT-based fast linear convolution into `d[0..dsize+rsize-2]`.
 * @param[in,out] d     Input `d[0..dsize-1]`, allocated for `N = nexthipow2(dsize + rsize)` floats.
 * @param[in,out] r     Input `r[0..rsize-1]`, allocated for `N` floats (overwritten/undefined on return).
 * @param[in]     dsize Length of @p d.
 * @param[in]     rsize Length of @p r.
 * @note Slightly faster with both @p d and @p r aligned.
 */
static void fconv(	float* d,
					float* r,
					int dsize,
					int rsize	);
/**
 * @brief Direct cross-correlation of `d` and `r` into `d[0..pts-1]`.
 * @param[in,out] d     Input `d[0..dsize-1]`; overwritten with `d[0..pts-1]`.
 * @param[in]     r     Input `r[0..rsize-1]`.
 * @param[in]     dsize Length of @p d.
 * @param[in]     rsize Length of @p r.
 * @param[in]     pts   Number of lags to compute (`pts <= dsize`).
 * @note Faster with both @p d and @p r aligned.
 */
static void ccorr(float* d, float* r, int dsize,
					int rsize, int pts);
/**
 * @brief FFT-based fast cross-correlation of `d` and `r` into `d[0..dsize-1]`.
 * @param[in,out] d     Input `d[0..dsize-1]`, allocated for `N = nexthipow2(dsize + rsize)` floats.
 * @param[in,out] r     Input `r[0..rsize-1]`, allocated for `N` floats (overwritten/undefined on return).
 * @param[in]     dsize Length of @p d.
 * @param[in]     rsize Length of @p r.
 * @note Slightly faster with both @p d and @p r aligned.
 */
static void fccorr(	float* d,
					float* r,
					int dsize,
					int rsize	);
/** @brief Unbiased autocorrelation of `r[0..rsize-1]` into `d[0..dsize-1]` (`dsize <= rsize`). @param[out] d Output `d[dsize]`. @param[in] r Input `r[rsize]`. @param[in] dsize Output lags. @param[in] rsize Input length. @note Faster with @p r aligned. */
static void uacorr(float* d, float* r,
					int dsize, int rsize);
/** @brief Biased autocorrelation of `r[0..rsize-1]` into `d[0..dsize-1]` (`dsize <= rsize`). @param[out] d Output `d[dsize]`. @param[in] r Input `r[rsize]`. @param[in] dsize Output lags. @param[in] rsize Input length. @note Faster with @p r aligned. */
static void bacorr(float* d, float* r,
					int dsize, int rsize);
/** @brief FFT-based fast biased autocorrelation in place. @param[in,out] d Input `d[0..size-1]`, allocated for `nexthipow2(2 * size)` floats. @param[in] size Signal length. */
static void facorr(float* d, int size);

/** @} */

/** @name Elementary Complex Array Operations
 *  Interleaved format: `d[2*size] = {re[0], im[0], ..., re[size-1], im[size-1]}`.
 *  @{
 */

/** @brief Returns the complex sum of `d[2*size]`. @param[in] d Complex array `d[2*size]`. @param[in] size Element count. @return Complex sum. @note Faster with @p d aligned. */
static cpx cpxsum(float* d, int size);
/** @brief Returns the complex energy `<d, d*>`. @param[in] d Complex array `d[2*size]`. @param[in] size Element count. @return Energy. @note Faster with @p d aligned. */
static float cpxenergy(float* d, int size);
/** @brief Returns the complex power `<d, d*> / size`. @param[in] d Complex array `d[2*size]`. @param[in] size Element count. @return Power. @note Faster with @p d aligned. */
static float cpxpower(float* d, int size);
/** @brief Returns the complex RMS value `sqrt(<d, d*> / size)`. @param[in] d Complex array `d[2*size]`. @param[in] size Element count. @return RMS value. @note Faster with @p d aligned. */
static float cpxrms(float* d, int size);
/** @brief Returns the complex L2 norm `sqrt(<d, d*>)`. @param[in] d Complex array `d[2*size]`. @param[in] size Element count. @return L2 norm. @note Faster with @p d aligned. */
static float cpxnorm(float* d, int size);
/** @brief Normalizes complex array `d[2*size]` to L2 norm = `1`. @param[in,out] d Complex array `d[2*size]`. @param[in] size Element count. @return Scale factor (`1.0f` if zero energy). @note Faster with @p d aligned. */
static float cpxnormalize(float* d, int size);
/** @brief Complex conjugate `d* -> d` in place. @param[in,out] d Complex array `d[2*size]`. @param[in] size Element count. @note Faster with @p d aligned. */
static void cpxconj(float* d, int size);
/**
 * @brief Complex element-wise reciprocal `1/d -> d` in place.
 * @param[in,out] d         Complex array `d[2*size]`.
 * @param[in]     size      Element count.
 * @param[in]     fullrange If `true`, `|d| < 2.95e-39` yields signed infinity; if `false` (much faster),
 *                          `|d| < 1.09e-19` yields signed infinity (default: `false`).
 * @note Slightly faster with @p d aligned.
 */
static void cpxinv(float* d, int size,
				   bool fullrange=false);
/** @brief Complex magnitudes `|r| -> d` (`d == r` allowed). @param[out] d Real magnitudes `d[size]`. @param[in] r Complex input `r[2*size]`. @param[in] size Element count. @note Slightly faster with both aligned. */
static void cpxmag(float* d, float* r, int size);
/** @brief Complex squared magnitudes `|r|^2 -> d` (`d == r` allowed). @param[out] d Real powers `d[size]`. @param[in] r Complex input `r[2*size]`. @param[in] size Element count. @note Faster with both aligned. */
static void cpxpow(float* d, float* r, int size);
/** @brief Complex arguments in radians `atan2(Im, Re) -> d` (`d == r` allowed). @param[out] d Real angles `d[size]`. @param[in] r Complex input `r[2*size]`. @param[in] size Element count. */
static void cpxarg(float* d, float* r, int size);
/** @brief Prunes small complex elements: if `|z| <= lim`, sets `Re = rep, Im = 0`. @param[in,out] d Complex array `d[2*size]`. @param[in] lim Threshold. @param[in] rep Replacement real value. @param[in] size Element count. @note Slightly faster with @p d aligned. */
static void cpxprune(float* d, float lim,
						float rep, int size);
/** @brief Fills complex array `d[2*size]` with constant @p c. @param[out] d Output `d[2*size]`. @param[in] c Constant. @param[in] size Element count. @note Much faster with @p d aligned. */
static void cpxset(float* d, cpx c, int size);
/** @brief Copies complex array `r[2*size]` into `d[2*size]` (may overlap). @param[out] d Destination. @param[in] r Source. @param[in] size Element count. */
static void cpxcopy(float* d, float* r, int size);
/** @brief Swaps complex arrays `d[2*size]` and `r[2*size]`. @param[in,out] d Array 1. @param[in,out] r Array 2. @param[in] size Element count. @note Faster with both aligned. */
static void cpxswap(float* d, float* r, int size);
/** @brief Complex scalar addition `d + c -> d`. @param[in,out] d Complex array `d[2*size]`. @param[in] c Constant. @param[in] size Element count. @note Faster with @p d aligned. */
static void cpxadd(float* d, cpx c, int size);
/** @brief Complex vector addition `d + r -> d`. @param[in,out] d Complex array `d[2*size]`. @param[in] r Complex array `r[2*size]`. @param[in] size Element count. @note Faster with both aligned. */
static void cpxadd(float* d, float* r, int size);
/** @brief Complex scalar subtraction `d - c -> d`. @param[in,out] d Complex array `d[2*size]`. @param[in] c Constant. @param[in] size Element count. @note Faster with @p d aligned. */
static void cpxsub(float* d, cpx c, int size);
/** @brief Complex vector subtraction `d - r -> d`. @param[in,out] d Complex array `d[2*size]`. @param[in] r Complex array `r[2*size]`. @param[in] size Element count. @note Faster with both aligned. */
static void cpxsub(float* d, float* r, int size);
/** @brief Complex scalar multiplication `c * d -> d`. @param[in,out] d Complex array `d[2*size]`. @param[in] c Constant. @param[in] size Element count. @note Faster with @p d aligned. */
static void cpxmul(float* d, cpx c, int size);
/** @brief Complex vector multiplication `d * r -> d`. @param[in,out] d Complex array `d[2*size]`. @param[in] r Complex array `r[2*size]`. @param[in] size Element count. @note Faster with both aligned. */
static void cpxmul(float* d, float* r, int size);
/** @brief Complex multiply-accumulate `d + c * r -> d`. @param[in,out] d Accumulator `d[2*size]`. @param[in] r Input `r[2*size]`. @param[in] c Complex scalar. @param[in] size Element count. @note Faster with both aligned. */
static void cpxmac(float* d, float* r,
					cpx c, int size);
/** @brief Returns the Hermitian dot product `<d, r*>`. @param[in] d Complex array `d[2*size]`. @param[in] r Complex array `r[2*size]`. @param[in] size Element count. @return Complex dot product. @note Faster with both aligned. */
static cpx cpxdotp(float* d, float* r, int size);
/** @brief Extracts real parts `Re(d) -> re` (`re == d` allowed). @param[out] re Real array `re[size]`. @param[in] d Complex array `d[2*size]`. @param[in] size Element count. */
static void cpxre(float* re, float* d, int size);
/** @brief Extracts imaginary parts `Im(d) -> im` (`im == d` allowed). @param[out] im Real array `im[size]`. @param[in] d Complex array `d[2*size]`. @param[in] size Element count. */
static void cpxim(float* im, float* d, int size);
/** @brief Combines separate real and imaginary arrays into interleaved complex `d[2*size]`. @param[out] d Complex output `d[2*size]`. @param[in] re Real part `re[size]` (`NULL` sets `Re = 0`). @param[in] im Imaginary part `im[size]` (`NULL` sets `Im = 0`). @param[in] size Element count. */
static void realtocpx(float* d, float* re,
						float* im, int size);
/**
 * @brief Converts polar arrays `(mag, arg)` to interleaved Cartesian complex `d[2*size]`.
 * @param[out] d    Complex output `d[2*size]`.
 * @param[in]  mag  Magnitudes `mag[size]`.
 * @param[in]  arg  Arguments in radians `arg[size]`.
 * @param[in]  size Element count.
 * @note Relative error `< 1.1e-6` for `|arg| < 2*pi`. Slightly faster with @p d aligned.
 */
static void cpxptc(float* d, float* mag,
				   float* arg, int size);
/**
 * @brief Replaces the magnitude of complex array `d[2*size]` with `mag[size]` while preserving phase.
 * @param[in,out] d    Complex array `d[2*size]` (`(0, 0)` remains `(0, 0)`).
 * @param[in]     mag  New magnitudes `mag[size]`.
 * @param[in]     size Element count.
 * @note Slightly faster with both @p d and @p mag aligned.
 */
static void cpxcombine(float* d, float* mag,
					   int size);

/** @} */

/** @name Special Array Operations
 *  @{
 */

/** @brief Converts `float` array `r[size]` to `double` array `d[size]`. @param[out] d Destination. @param[in] r Source. @param[in] size Length. */
static void ftod(double* d, float* r, int size);
/** @brief Converts `double` array `r[size]` to `float` array `d[size]`. @param[out] d Destination. @param[in] r Source. @param[in] size Length. */
static void dtof(float* d, double* r, int size);
/** @brief Converts `float` array `r[size]` to `int` array `d[size]`, rounding to nearest and clipping to `[-2^31, 2^31-1]`. @param[out] d Destination. @param[in] r Source. @param[in] size Length. @note Faster with both aligned. */
static void ftoi(int* d, float* r, int size);
/** @brief Converts `int` array `r[size]` to `float` array `d[size]`. @param[out] d Destination. @param[in] r Source. @param[in] size Length. @note Faster with both aligned. */
static void itof(float* d, int* r, int size);
/** @brief Interleaves `r[n] -> d[n * interval + offset]` for `n = 0..rsize-1`; skipped elements of `d` are unchanged. @param[in,out] d Destination. @param[in] r Source `r[rsize]`. @param[in] rsize Source length. @param[in] interval Stride. @param[in] offset Start offset (`>= 0`). */
static void interleave(float* d, float* r,int rsize,
						int interval, int offset);
/** @brief Deinterleaves `r[n * interval + offset] -> d[n]` for `n = 0..dsize-1` (`d == r` ok if `offset >= (dsize-1)*(1-interval)`). @param[out] d Destination `d[dsize]`. @param[in] r Source. @param[in] dsize Output length. @param[in] interval Stride. @param[in] offset Start offset (`>= 0`). */
static void deinterleave(float* d, float* r,
				int dsize, int interval,int offset);
/** @brief Evaluates real polynomial `sum(i=0..order) c[i]*d[n]^i -> d[n]` (`float` coeffs, very fast). @param[in,out] d Array `d[dsize]`. @param[in] dsize Length. @param[in] c Coefficients `c[0..order]`. @param[in] order Degree. */
static void polyval(float* d, int dsize, float* c,
					int order);
/** @brief Evaluates real polynomial `sum(i=0..order) c[i]*d[n]^i -> d[n]` (`double` coeffs). @param[in,out] d Array `d[dsize]`. @param[in] dsize Length. @param[in] c Coefficients `c[0..order]`. @param[in] order Degree. */
static void polyval(float* d, int dsize, double* c,
					int order);
/** @brief Evaluates real polynomial at complex points `d[2*dsize]` (`float` coeffs). @param[in,out] d Complex array `d[2*dsize]`. @param[in] dsize Element count. @param[in] c Coefficients `c[0..order]`. @param[in] order Degree. */
static void cpxpolyval(float* d, int dsize,
					   float* c, int order);
/** @brief Evaluates real polynomial at complex points `d[2*dsize]` (`double` coeffs). @param[in,out] d Complex array `d[2*dsize]`. @param[in] dsize Element count. @param[in] c Coefficients `c[0..order]`. @param[in] order Degree. */
static void cpxpolyval(float* d, int dsize,
					   double* c, int order);
/** @brief Evaluates Chebyshev series `sum(i=0..order) c[i]*T_i(d[n]) -> d[n]` (`float` coeffs, very fast). @param[in,out] d Array `d[dsize]`. @param[in] dsize Length. @param[in] c Coefficients `c[0..order]`. @param[in] order Degree. */
static void chebyval(float* d, int dsize,
						float* c, int order);
/** @brief Evaluates Chebyshev series `sum(i=0..order) c[i]*T_i(d[n]) -> d[n]` (`double` coeffs). @param[in,out] d Array `d[dsize]`. @param[in] dsize Length. @param[in] c Coefficients `c[0..order]`. @param[in] order Degree. */
static void chebyval(float* d, int dsize,
						double* c, int order);
/** @brief Finds local maxima in `d[size]` (endpoints are never classified as peaks). @param[in] d Input `d[size]`. @param[out] idx Peak indices `idx[0..count-1]` (allocate `size`). @param[in] size Length. @return Number of peaks found. */
static int findpeaks(float* d, int* idx, int size);
/** @brief Finds local minima in `d[size]` (endpoints are never classified as dips). @param[in] d Input `d[size]`. @param[out] idx Dip indices `idx[0..count-1]` (allocate `size`). @param[in] size Length. @return Number of dips found. */
static int finddips(float* d, int* idx, int size);
/** @brief Sorts `d[size]` in descending order (`d[n] >= d[n+1]`) via quicksort and records original indices in `idx[size]`. @param[in,out] d Data `d[size]`. @param[out] idx Original indices `idx[size]`. @param[in] size Length. */
static void isort(float* d, int* idx, int size);
/**
 * @brief Splits `d[size]` into two complementary subsets based on `sel[i] > 0` (`a`/`aidx`) vs. `<= 0` (`b`/`bidx`).
 * @param[in]  d    Full dataset `d[size]`.
 * @param[in]  sel  Selector array `sel[size]`.
 * @param[out] a    Optional subset A `a[size]` (`NULL` skips both @p a and @p b; `a == d` ok).
 * @param[out] b    Optional subset B `b[size]` (`NULL` skips both @p b and @p bidx; `b == d` ok).
 * @param[out] aidx Optional indices for A `aidx[size]` (`NULL` skips both @p aidx and @p bidx).
 * @param[out] bidx Optional indices for B `bidx[size]` (`NULL` skips @p bidx).
 * @param[in]  size Dataset length.
 * @return Number of elements in subset A (`bsize = size - asize`).
 */
static int select(	float* d,
					float* sel,
					float* a,
					float* b,
					int* aidx,
					int* bidx,
					int size	);
/** @brief Binary-search inverse of a monotonically increasing table `d[size]`. @param[in] d Monotonically increasing table `d[size]`. @param[in] x Target value. @param[in] size Length. @return Index `i` of largest `d[i] <= x` (`0` if `d[0] > x`). @note Use nearesti() for non-monotonic tables. */
static int mtabinv(float* d, float x, int size);
/** @brief Unwraps phase data `d[size]` in radians from `[-pi, pi]` to continuous phase. @param[in,out] d Phase array `d[size]`. @param[in] size Length. */
static void unwrap(float* d, int size);
/** @brief Linearly maps `d[size]` from `[rlo, rhi]` to `[dlo, dhi]` without clipping. @param[in,out] d Array `d[size]`. @param[in] size Length. @param[in] dhi Target upper bound. @param[in] dlo Target lower bound. @param[in] rhi Source upper bound. @param[in] rlo Source lower bound. @note Faster with @p d aligned. */
static void maplin(float* d, int size,
				   float dhi, float dlo,
				   float rhi, float rlo);
/** @brief Linear crossfade from `d` to `r` across `size` samples (`-> d`). @param[in,out] d Start signal `d[size]`. @param[in] r End signal `r[size]`. @param[in] size Length. */
static void xfade(float* d, float* r, int size);
/** @brief Weighted crossfade `(1 - w[n])*d[n] + w[n]*r[n] -> d[n]`. @param[in,out] d Start signal `d[size]`. @param[in] r End signal `r[size]`. @param[in] w Weights `w[size]`. @param[in] size Length. */
static void xfade(float* d, float* r, float* w,
				  int size);
/** @brief Equal-power crossfade from `d` to `r` (`-> d`) for uncorrelated equal-power signals. @param[in,out] d Start signal `d[size]`. @param[in] r End signal `r[size]`. @param[in] size Length. */
static void pxfade(float* d, float* r, int size);
/**
 * @brief Fast linearly interpolated cyclic table lookup.
 * @param[out] d      Generated output `d[dsize]`.
 * @param[in]  dsize  Number of samples to generate.
 * @param[in]  t      Lookup table `t[0..2^ltsize]` with guard sample `t[2^ltsize] = t[0]`.
 * @param[in]  ltsize Base-2 log of table period (`N = 2^ltsize`).
 * @param[in]  start  Initial table index in `[0, 2^ltsize)` (default: `0`).
 * @param[in]  step   Index increment per sample (`>= 0`; default: `1.0f`).
 * @return Next start index for seamless block continuation.
 */
static float linlookup(	float* d,
						int dsize,
						float* t,
						int ltsize,
						float start=0,
						float step=1.0f	);

/** @} */

/** @name Elementary Real Matrix Operations
 *  Row-major storage: `a(m, n)` is stored in `a[m*n] = {a11, ..., a1n, a21, ..., a2n, ..., am1, ..., amn}`.
 *  @{
 */

/** @brief Returns the determinant of square matrix `a(n, n)`. @param[in] a Matrix `a[n*n]`. @param[in] n Dimension. @return Determinant. */
static float mdet(float* a, int n);
/** @brief Returns the trace of square matrix `a(n, n)`. @param[in] a Matrix `a[n*n]`. @param[in] n Dimension. @return Trace. */
static float mtrace(float* a, int n);
/** @brief Transposes matrix `a(m, n)` in place to `a(n, m)`. @param[in,out] a Matrix `a[m*n]`. @param[in] m Rows. @param[in] n Columns. */
static void mxpose(float* a, int m, int n);
/** @brief Writes the `n x n` identity matrix into `a[n*n]`. @param[out] a Matrix `a[n*n]`. @param[in] n Dimension. */
static void mident(float* a, int n);
/** @brief Scalar matrix multiplication `c * a(m, n) -> a(m, n)`. @param[in,out] a Matrix `a[m*n]`. @param[in] c Scalar. @param[in] m Rows. @param[in] n Columns. @note Faster with @p a aligned. */
static void mmul(float* a, float c, int m, int n);
/** @brief Matrix addition `a(m, n) + b(m, n) -> a(m, n)`. @param[in,out] a Matrix `a[m*n]`. @param[in] b Matrix `b[m*n]`. @param[in] m Rows. @param[in] n Columns. @note Faster with both aligned. */
static void madd(float* a, float* b, int m, int n);
/** @brief Matrix subtraction `a(m, n) - b(m, n) -> a(m, n)`. @param[in,out] a Matrix `a[m*n]`. @param[in] b Matrix `b[m*n]`. @param[in] m Rows. @param[in] n Columns. @note Faster with both aligned. */
static void msub(float* a, float* b, int m, int n);
/** @brief Matrix-vector product `d(m) = a(m, n) * r(n)`. @param[out] d Output `d[m]`. @param[in] a Matrix `a[m*n]`. @param[in] r Vector `r[n]`. @param[in] m Rows. @param[in] n Columns. @note Faster with @p a and @p r aligned and @p n a multiple of 4. */
static void mmulv(	float* d, float* a,
					float* r, int m, int n	);
/** @brief Transposed matrix-vector product `d(n) = a(m, n)^T * r(m)`. @param[out] d Output `d[n]`. @param[in] a Matrix `a[m*n]`. @param[in] r Vector `r[m]`. @param[in] m Rows. @param[in] n Columns. @note Roughly half the speed of mmulv(). */
static void mtmulv(	float* d, float* a,
					float* r, int m, int n	);
/** @brief Matrix-matrix product `c(m, p) = a(m, n) * b(n, p)`. @param[out] c Output `c[m*p]`. @param[in] a Matrix `a[m*n]`. @param[in] b Matrix `b[n*p]`. @param[in] m Rows of A. @param[in] n Inner dim. @param[in] p Cols of B. */
static void mmulm(	float* c, float* a, float* b,
					int m, int n, int p	);
/**
 * @brief Computes `a <- b^-1 * a` for square `b(m, m)` and `a(m, n)`.
 * @param[in,out] a Matrix `a[m*n]` (left unchanged if `det(b) == 0`).
 * @param[in,out] b Matrix `b[m*m]` (overwritten/undefined on return).
 * @param[in]     m Rows of @p a / dimension of @p b.
 * @param[in]     n Columns of @p a.
 * @return Determinant of @p b.
 */
static float minvmulm(	float* a,
						float* b,
						int m,
						int n	);

/** @} */

/** @name Filters and Delays
 *  @{
 */

/**
 * @brief Static integer delay line shifting `r` by @p n sampling intervals into `d`.
 * @param[out]    d    Delayed output `d[size]`.
 * @param[in]     r    Input signal `r[size]`.
 * @param[in]     size Block length.
 * @param[in,out] c    Continuation buffer `c[0..n-1]` (zero-initialize before first call).
 * @param[in,out] cp   Continuation pointer (initialize to `0` before first call).
 * @param[in]     n    Delay length in samples.
 */
static void delay(	float* d,
					float* r,
					int size,
					float* c,
					int& cp,
					int n		);
/**
 * @brief Static FIR filter `H(z) = b[0] + b[1]*z^-1 + ... + b[order]*z^-order` (`float` coeffs).
 * @param[in,out] d     Signal `d[size]` filtered in place.
 * @param[in]     size  Block length (safe no-op if `<= 0`).
 * @param[in]     b     Filter coefficients `b[0..order]`.
 * @param[in]     order Filter order (safe no-op if `<= 0`).
 * @param[in,out] c     Continuation data `c[0..order-1]` (zero-initialize before first call).
 * @note Allocates a temporary buffer of `order` floats on each call; use the 6-parameter overload
 *       with a caller-supplied scratch buffer for real-time audio callbacks.
 */
static void fir(	float* d, int size,	float* b,
					int order, float* c	);
/**
 * @brief Static FIR filter `H(z) = b[0] + b[1]*z^-1 + ... + b[order]*z^-order` (`double` coeffs).
 * @param[in,out] d     Signal `d[size]` filtered in place.
 * @param[in]     size  Block length (safe no-op if `<= 0`).
 * @param[in]     b     Filter coefficients `b[0..order]`.
 * @param[in]     order Filter order (safe no-op if `<= 0`).
 * @param[in,out] c     Continuation data `c[0..order-1]` (zero-initialize before first call).
 * @note Allocates a temporary buffer of `order` floats on each call; use the 6-parameter overload
 *       with a caller-supplied scratch buffer for real-time audio callbacks.
 */
static void fir(	float* d, int size,	double* b,
					int order, float* c	);
/**
 * @brief Real-time-safe static FIR filter (`float` coeffs) using a caller-supplied scratch buffer.
 * @param[in,out] d     Signal `d[size]` filtered in place.
 * @param[in]     size  Block length (safe no-op if `<= 0`).
 * @param[in]     b     Filter coefficients `b[0..order]`.
 * @param[in]     order Filter order (safe no-op if `<= 0`).
 * @param[in,out] c     Continuation data `c[0..order-1]` (zero-initialize before first call).
 * @param[out]    work  Caller-supplied scratch buffer `work[0..order-1]` (no heap allocation).
 */
static void fir(	float* d, int size,	float* b,
					int order, float* c,
					float* work	);
/**
 * @brief Real-time-safe static FIR filter (`double` coeffs) using a caller-supplied scratch buffer.
 * @param[in,out] d     Signal `d[size]` filtered in place.
 * @param[in]     size  Block length (safe no-op if `<= 0`).
 * @param[in]     b     Filter coefficients `b[0..order]`.
 * @param[in]     order Filter order (safe no-op if `<= 0`).
 * @param[in,out] c     Continuation data `c[0..order-1]` (zero-initialize before first call).
 * @param[out]    work  Caller-supplied scratch buffer `work[0..order-1]` (no heap allocation).
 */
static void fir(	float* d, int size,	double* b,
					int order, float* c,
					float* work	);
/**
 * @brief Static all-pole IIR filter `H(z) = 1 / (1 + a[1]*z^-1 + ... + a[order]*z^-order)`.
 * @param[in,out] d     Signal `d[size]` filtered in place.
 * @param[in]     size  Block length.
 * @param[in]     a     Denominator coefficients `a[0..order]` (`a[0]` is ignored).
 * @param[in]     order Filter order.
 * @param[in,out] c     Continuation data `c[0..order-1]` (zero-initialize before first call).
 * @note Anti-denormal scheme sets output elements with `|value| < 1e-15` to zero.
 */
static void iir(	float* d,
					int size,
					double* a,
					int order,
					double* c	);
/**
 * @brief Static 1st-order IIR section `H(z) = (b[0] + b[1]*z^-1) / (1 + a[1]*z^-1)`.
 * @param[in,out] d    Signal `d[size]` filtered in place.
 * @param[in]     size Block length.
 * @param[in]     a    Denominator coefficients `a[0..1]` (`a[0]` is ignored).
 * @param[in]     b    Numerator coefficients `b[0..1]`.
 * @param[in,out] c    Continuation data `c[0]` (zero-initialize before first call).
 * @note Anti-denormal scheme adds output noise spectrally concentrated at `0` and `fs/2` (amplitude ~`1e-15`).
 */
static void iir1(	float* d,
					int size,
					float* a,
					float* b,
					float* c	);
/**
 * @brief Time-varying (auto-evolving) 1st-order IIR section linearly interpolating start to end coefficients across the block.
 * @param[in,out] d    Signal `d[size]` filtered in place.
 * @param[in]     size Block length.
 * @param[in]     as   Start denominator coefficients `as[0..1]` (`as[0]` ignored).
 * @param[in]     ae   End denominator coefficients `ae[0..1]` (`ae[0]` ignored).
 * @param[in]     bs   Start numerator coefficients `bs[0..1]`.
 * @param[in]     be   End numerator coefficients `be[0..1]`.
 * @param[in,out] c    Continuation data `c[0]` (zero-initialize before first call).
 * @note Anti-denormal scheme adds output noise spectrally concentrated at `0` and `fs/2` (amplitude ~`1e-15`).
 */
static void viir1(	float* d,
					int size,
					float* as, float* ae,
					float* bs, float* be,
					float* c				);
/**
 * @brief Static direct-form 1 biquad `H(z) = (b[0] + b[1]*z^-1 + b[2]*z^-2) / (1 + a[1]*z^-1 + a[2]*z^-2)`.
 * @param[in,out] d    Signal `d[size]` filtered in place.
 * @param[in]     size Block length.
 * @param[in]     a    Denominator coefficients `a[0..2]` (`a[0]` is ignored).
 * @param[in]     b    Numerator coefficients `b[0..2]`.
 * @param[in,out] c    Continuation data `c[0..1]` (zero-initialize before first call).
 * @note Anti-denormal scheme adds output noise spectrally concentrated at `0` and `fs/2` (amplitude ~`1e-15`).
 */
static void biquad(	float* d,
					int size,
					double* a,
					double* b,
					double* c);
/** @brief 3-point running median filter in place. @param[in,out] d Signal `d[size]`. @param[in] size Length. @param[in,out] c Continuation data `c[0..1]` (init `0`). */
static void med3(	float* d, int size, float* c );
/** @brief 5-point running median filter in place. @param[in,out] d Signal `d[size]`. @param[in] size Length. @param[in,out] c Continuation data `c[0..3]` (init `0`). */
static void med5(	float* d, int size, float* c );

/** @} */

/** @name System Analysis
 *  @{
 */

/**
 * @brief Evaluates the frequency response of discrete-time LTI system `H(z) = sum(b[i]*z^-i) / sum(a[i]*z^-i)`.
 * @param[out] mag    Linear magnitude response `mag[size]`.
 * @param[out] phase  Phase response `phase[size]` in radians wrapped to `[-pi, pi]`.
 * @param[in]  f      Evaluation frequencies `f[size]` as fractions of the sample rate.
 * @param[in]  size   Number of frequency points.
 * @param[in]  a      Denominator coefficients `a[0..aorder]`.
 * @param[in]  aorder Denominator order.
 * @param[in]  b      Numerator coefficients `b[0..border]`.
 * @param[in]  border Numerator order.
 */
static void freqz(	float* mag,
					float* phase,
					float* f,
					int size,
					double* a,
					int aorder,
					double* b,
					int border	);
/**
 * @brief Evaluates the frequency response of continuous-time LTI system `G(s) = sum(b[i]*s^i) / sum(a[i]*s^i)`.
 * @param[out] mag    Linear magnitude response `mag[size]`.
 * @param[out] phase  Phase response `phase[size]` in radians wrapped to `[-pi, pi]`.
 * @param[in]  f      Evaluation frequencies `f[size]` in Hz.
 * @param[in]  size   Number of frequency points.
 * @param[in]  a      Denominator coefficients `a[0..aorder]`.
 * @param[in]  aorder Denominator order.
 * @param[in]  b      Numerator coefficients `b[0..border]`.
 * @param[in]  border Numerator order.
 */
static void freqs(	float* mag,
					float* phase,
					float* f,
					int size,
					float* a,
					int aorder,
					float* b,
					int border	);
/**
 * @brief Evaluates the group delay (in sampling intervals) of discrete-time LTI system `H(z)`.
 * @param[out] gdelay Group delay `gdelay[size]` in samples.
 * @param[in]  f      Evaluation frequencies `f[size]` as fractions of the sample rate.
 * @param[in]  size   Number of frequency points.
 * @param[in]  a      Denominator coefficients `a[0..aorder]`.
 * @param[in]  aorder Denominator order.
 * @param[in]  b      Numerator coefficients `b[0..border]`.
 * @param[in]  border Numerator order.
 */
static void gdelz(	float* gdelay,
					float* f,
					int size,
					double* a,
					int aorder,
					double* b,
					int border	);
/**
 * @brief Evaluates the group delay (in seconds) of continuous-time LTI system `G(s)`.
 * @param[out] gdelay Group delay `gdelay[size]` in seconds.
 * @param[in]  f      Evaluation frequencies `f[size]` in Hz.
 * @param[in]  size   Number of frequency points.
 * @param[in]  a      Denominator coefficients `a[0..aorder]`.
 * @param[in]  aorder Denominator order.
 * @param[in]  b      Numerator coefficients `b[0..border]`.
 * @param[in]  border Numerator order.
 */
static void gdels(	float* gdelay,
					float* f,
					int size,
					float* a,
					int aorder,
					float* b,
					int border	);

/** @} */

/** @name Statistics
 *  Standard versions operate directly on `d[size]`; `pd*` versions operate on weighted
 *  distribution pairs `{unnormalized probability d[i], value r[i]}`.
 *  @{
 */

/** @brief Arithmetic mean of `d[size]`. @param[in] d Data `d[size]`. @param[in] size Length. @return Mean. @note Faster with @p d aligned. */
static float mean(float* d, int size);
/** @brief Weighted arithmetic mean (barycenter) of distribution `{d[i], r[i]}`. @param[in] d Unnormalized probabilities `d[size]`. @param[in] r Values `r[size]`. @param[in] size Length. @return Weighted mean. @note Much faster with both aligned. */
static float pdmean(float* d, float* r, int size);
/** @brief Unbiased sample variance of `d[size]`. @param[in] d Data `d[size]`. @param[in] size Length. @return Variance. @note Faster with @p d aligned. */
static float var(float* d, int size);
/** @brief Unbiased variance of distribution `{d[i], r[i]}`. @param[in] d Unnormalized probabilities `d[size]`. @param[in] r Values `r[size]`. @param[in] size Length. @return Variance. */
static float pdvar(float* d, float* r, int size);
/** @brief Average absolute deviation of `d[size]` around central tendency @p m (e.g., mean or median). @param[in] d Data `d[size]`. @param[in] size Length. @param[in] m Central value. @return AAD. */
static float aad(float* d, int size, float m);
/** @brief Median of `d[size]`. @param[in] d Data `d[size]`. @param[in] size Length. @return Median. */
static float median(float* d, int size);
/** @brief Median absolute deviation of `d[size]`. @param[in] d Data `d[size]`. @param[in] size Length. @return MAD. @note Robust to outliers, slower than aad(). */
static float mad(float* d, int size);
/** @brief Computes the @p p-quantile of `d[size]` using Hazen's rule. @param[in] d Data `d[size]`. @param[in] p Quantile in `[0, 1]`. @param[in] size Length. @return p-quantile. */
static float quantile(float* d, float p, int size);
/** @brief Geometric mean of `d[size]`. @param[in] d Data `d[size]`. @param[in] size Length. @return Geometric mean. */
static float gmean(float* d, int size);
/** @brief Harmonic mean of `d[size]`. @param[in] d Data `d[size]`. @param[in] size Length. @return Harmonic mean. */
static float hmean(float* d, int size);
/** @brief Sample covariance of `x[size]` and `y[size]`. @param[in] x Data X. @param[in] y Data Y. @param[in] size Length. @return Covariance. @note Faster with both aligned. */
static float cov(float* x, float* y, int size);
/** @brief Pearson product-moment correlation of `x[size]` and `y[size]`. @param[in] x Data X. @param[in] y Data Y. @param[in] size Length. @return Correlation. @note Faster with both aligned. */
static float cpears(float* x, float* y, int size);
/** @brief Spearman's rank correlation of `x[size]` and `y[size]`. @param[in] x Data X. @param[in] y Data Y. @param[in] size Length. @return Rank correlation. */
static float cspear(float* x, float* y, int size);
/** @brief Kendall tau rank correlation of `x[size]` and `y[size]`. @param[in] x Data X. @param[in] y Data Y. @param[in] size Length. @return Tau correlation. @note Prefer cspear() for large @p size. */
static float ckend(float* x, float* y, int size);
/**
 * @brief Multiple linear regression `y_est[j] = c[0] + sum(i=1..n) c[i] * x[(i-1)*size + j]`.
 * @param[out]    c    Regression coefficients `c[0..n]`.
 * @param[in]     x    Regressors `x[n * size] = {x1[size], ..., xn[size]}`.
 * @param[in,out] y    Dependent data `y[size]`; overwritten with residual `y - y_est`.
 * @param[in]     size Number of observations.
 * @param[in]     n    Number of regressors (`n < size`).
 * @param[out]    p    Optional `p[0..1]` receiving `{p-value, F-value}` for `H0: c[1..n] = 0`.
 * @param[out]    sdc  Optional `sdc[0..n]` receiving standard deviations of `c[0..n]`.
 * @param[in,out] cov  Optional `(n+1)*(n+1)` covariance cache: set `cov[0] <= 0` on first call to save,
 *                     then pass unchanged (`cov[0] > 0`) to reuse across repeated regressions with the same @p x.
 * @return `cpx` `{R^2, Akaike model efficiency}` (higher `im` indicates a better model).
 */
static cpx linreg(		float* c,
						float* x,
						float* y,
						int size,
						int n,
						float* p=NULL,
						float* sdc=NULL,
						float* cov=NULL		);
/**
 * @brief Fits a weighted least-squares polynomial `y_est(x) = sum(i=0..d) c[i]*x^i`.
 * @param[out]    c    Polynomial coefficients `c[0..d]`.
 * @param[in]     d    Polynomial degree (`d < size`).
 * @param[in]     size Number of `(x, y)` pairs.
 * @param[in]     x    Abscissas `x[size]`.
 * @param[in,out] y    Ordinates `y[size]`; overwritten with residual `y - y_est`.
 * @param[in]     w    Optional weights `w[size]` (`NULL` for unweighted).
 * @note Use SpecMath::chebyapprox() for noise-free uniformly tabulated functions.
 */
static void polyfit(	float* c,
						int d,
						int size,
						float* x,
						float* y,
						float* w=NULL	);
/**
 * @brief Classifies `d[dsize]` into @p bins equal-width histogram bins over `[dmin, dmax]`.
 * @param[in]  d     Data `d[dsize]`.
 * @param[out] bin   Bin counts `bin[bins]`.
 * @param[in]  dsize Number of data elements.
 * @param[in]  bins  Number of bins.
 * @param[in]  dmin  Lower range bound (maps to `bin[0]`).
 * @param[in]  dmax  Upper range bound (maps to `bin[bins-1]`).
 * @return Number of values outside `[dmin, dmax]`.
 */
static int histogram(	float* d, int* bin,
						int dsize, int bins,
						float dmin, float dmax );
/**
 * @brief Produces ascending quantile-quantile pairs in `x[size]` and `y[size]`.
 * @param[in,out] x    X data `x[size]` (replaced by standard normal quantiles if `norm == true`).
 * @param[in,out] y    Y data `y[size]` sorted in ascending order.
 * @param[in]     size Length.
 * @param[in]     norm If `true`, compare @p y against standard normal quantiles (default: `false`).
 */
static void qqpairs(	float* x,
						float* y,
						int size,
						bool norm=false	);
/**
 * @brief Median-based outlier detector insensitive to masking effects.
 * @param[out] score Outlier scores `score[size]` in `[-1, inf)` (`> 0` indicates suspected outlier).
 * @param[in]  d     Data `d[size]`.
 * @param[in]  size  Length.
 * @param[in]  th    Relative detection threshold (default: `1.0f`).
 * @return Number of detected outliers.
 */
static int outliers(	float* score,
						float* d,
						int size,
						float th=1.0f	);
/**
 * @brief Grubbs' test for a single outlier in a normally distributed dataset.
 * @param[in]  d    Data `d[size]`.
 * @param[in]  size Length.
 * @param[out] idx  Optional `idx[0]` receiving index of the element farthest from the mean.
 * @param[in]  mv   Optional `{mean(d), var(d)}` for faster execution (`NULL` to compute internally).
 * @return p-value.
 */
static float grubbs(	float* d,
						int size,
						int* idx=NULL,
						float* mv=NULL	);
/**
 * @brief One-sample or two-sample Student's t-test.
 * @param[in]  ref      Reference difference (usually `0`).
 * @param[in]  xsize    Sample size of X.
 * @param[in]  xmean    Arithmetic mean of X.
 * @param[in]  xvar     Unbiased variance of X.
 * @param[in]  onesided `false`: test `mean(x)-mean(y) = ref`; `true`: test `<= ref` (default: `false`).
 * @param[in]  ysize    `> 0`: unpaired 2-sample test; `<= 0`: 1-sample or paired 2-sample test (default: `0`).
 * @param[in]  ymean    Arithmetic mean of Y (default: `0`).
 * @param[in]  yvar     Unbiased variance of Y (default: `0`).
 * @param[out] t        Optional `t[0]` receiving the t-statistic.
 * @return `cpx` `{p-value, Cohen's d}`.
 */
static cpx ttest(		float ref,
						int xsize,
						float xmean,
						float xvar,
						bool onesided=false,
						int ysize=0,
						float ymean=0,
						float yvar=0,
						float* t=NULL			);
/**
 * @brief F-test for equality of variances of two normally distributed datasets.
 * @param[in] xvar     Unbiased variance of X.
 * @param[in] xsize    Sample size of X (`< 1e6`).
 * @param[in] yvar     Unbiased variance of Y.
 * @param[in] ysize    Sample size of Y (`< 1e6`; `<= 0` treats @p yvar as known exact variance).
 * @param[in] onesided `false`: test `var(x) = var(y)`; `true`: test `var(x) <= var(y)` (default: `false`).
 * @return p-value.
 * @note Use levtest() for non-normal distributions or sizes `>= 1e6`.
 */
static float ftest(		float xvar,
						int xsize,
						float yvar,
						int ysize,
						bool onesided=false		);
/**
 * @brief Levene or Brown-Forsythe test for equality of variances of arbitrary distributions.
 * @param[in] x        Dataset X `x[xsize]`.
 * @param[in] xsize    Length of X.
 * @param[in] y        Dataset Y `y[ysize]`.
 * @param[in] ysize    Length of Y.
 * @param[in] onesided `false`: test `var(x) = var(y)`; `true`: test `var(x) <= var(y)` (default: `false`).
 * @param[in] bf       `false`: Levene test (symmetric); `true`: Brown-Forsythe test (skewed; default: `false`).
 * @return p-value.
 */
static float levtest(	float* x,
						int xsize,
						float* y,
						int ysize,
						bool onesided=false,
						bool bf=false			);
/**
 * @brief Pearson's chi-squared goodness-of-fit / contingency test.
 * @param[in] fo    Observed frequencies `fo[size]`.
 * @param[in] fe    Expected frequencies or bin probabilities `fe[size]` (all elements must be `> 0`).
 * @param[in] size  Number of bins (`< 1e6`).
 * @param[in] rdf   Degrees-of-freedom reduction (`dof = size - rdf`, `rdf < size`; default: `1`).
 * @param[in] yates If `true`, apply Yates' continuity correction (default: `false`).
 * @return `cpx` `{p-value, chi-squared}`.
 */
static cpx chi2test(	float* fo,
						float* fe,
						int size,
						int rdf=1,
						bool yates=false		);
/**
 * @brief Binomial test for two-category observations with category-A probability @p pa.
 * @param[in] pa       Hypothesized probability of category A.
 * @param[in] asize    Observed count of category A elements.
 * @param[in] tsize    Total sample size (`< 1e6`).
 * @param[in] onesided `false`: two-sided conservative p-value; `true`: exact probability of observing `>= asize` (default: `false`).
 * @return p-value.
 */
static float binomtest(	float pa,
						int asize,
						int tsize,
						bool onesided=false		);
/** @brief Normal distribution CDF `Phi(x)`. @param[in] x Value. @param[in] mean Mean. @param[in] std Standard deviation. @return `Phi(x)`. @note Use cdfcn() for precision in the upper tail. */
static float cdfn(float x, float mean, float std);
/** @brief Normal distribution complementary CDF `1 - Phi(x)`. @param[in] x Value. @param[in] mean Mean. @param[in] std Standard deviation. @return `1 - Phi(x)`. @note Use cdfn() for precision in the lower tail. */
static float cdfcn(float x, float mean, float std);
/** @brief Confidence interval of normally distributed data at confidence level @p a. @param[in] mean Mean. @param[in] std Standard deviation. @param[in] a Confidence level (default: `0.95f`). @return `cpx` `{x_low, x_high}`. */
static cpx civn(		float mean,
						float std,
						float a=0.95f	);

/** @} */

/** @name Storage
 *  Raw binary `float` array I/O. All functions return the number of elements processed, or `-1` on failure.
 *  @{
 */

/** @brief Saves `d[size]` to a raw binary float file. @param[in] d Data `d[size]`. @param[in] size Element count. @param[in] filename File path. @param[in] append If `true`, append to existing file (default: `false`). @return Elements written, or `-1` on failure. */
static int save(	float* d, int size,
					char* filename,
					bool append=false	);
/** @brief Loads `size` floats from a raw binary float file into `d`. @param[out] d Destination `d[size]`. @param[in] size Element count. @param[in] filename File path. @param[in] offset Starting element offset (default: `0`). @return Elements read, or `-1` on failure. */
static int load(	float* d, int size,
					char* filename,
					int offset=0		);
/** @brief Returns the number of `float` elements in a raw binary file, or `-1` if inaccessible. @param[in] filename File path. @return Element count, or `-1`. */
static int getsize(	char* filename		);

/** @} */

/** @name Auxiliary Functions
 *  @{
 */

/** @brief Returns the smallest power of 2 greater than or equal to @p i. @param[in] i Input integer. @return Power of 2 `>= i`. */
static int nexthipow2(int i);
/** @brief Allocates a 16-byte SSE-aligned `float` array (falls back to `malloc` when `ICSTLIB_NO_SSEOPT` is defined). @param[in] size Element count. @return Pointer to array (free with ssefree()). */
static float* sseallocf(int size);
/** @brief Allocates a 16-byte SSE-aligned `double` array (falls back to `malloc` when `ICSTLIB_NO_SSEOPT` is defined). @param[in] size Element count. @return Pointer to array (free with ssefree()). */
static double* sseallocd(int size);
/** @brief Allocates a 16-byte SSE-aligned `int` array (falls back to `malloc` when `ICSTLIB_NO_SSEOPT` is defined). @param[in] size Element count. @return Pointer to array (free with ssefree()). */
static int* ssealloci(int size);
#ifndef ICSTLIB_NO_SSEOPT
	/** @brief Allocates a 16-byte aligned `__m128` array (available when SSE2 is enabled). @param[in] size Element count. @return Pointer to array (free with ssefree()). */
	static __m128* sseallocm128(int size);
	/** @brief Allocates a 16-byte aligned `__m128d` array (available when SSE2 is enabled). @param[in] size Element count. @return Pointer to array (free with ssefree()). */
	static __m128d* sseallocm128d(int size);
	/** @brief Allocates a 16-byte aligned `__m128i` array (available when SSE2 is enabled). @param[in] size Element count. @return Pointer to array (free with ssefree()). */
	static __m128i* sseallocm128i(int size);
#endif
/** @brief Frees memory allocated by `ssealloc*()`. @param[in] p Pointer returned by an `ssealloc*()` function. */
static void ssefree(void* p);
/** @brief Preallocates internal transform resources (recommended during startup when `ICSTLIB_USE_IPP` is enabled; no-op otherwise). */
static void PrepareTransforms();
/** @brief Frees resources allocated by PrepareTransforms() (call before application exit). */
static void UnPrepareTransforms();

/** @} */

//----------------------------- internal only ------------------------------------
private:
static void trigwin2(float* d, int size, double c0, double c1);
static void trigwin4(float* d, int size, double c0, double c1,
							double c2, double c3);
static double bessi0(double x);
static void qs(float* d, int* idx, int hi, int lo);
static float lu(float* a, int n, int* idx=NULL);
static int twopownton(int x);
#ifndef ICSTLIB_NO_SSEOPT 	
	static void randsse(float* d, int size, int n);
#endif
};

/**
 * @brief Fixed-length single-precision circular (ring) buffer.
 *
 * Any operation that would cause an overflow or underflow takes no action and returns `false`.
 *
 * @note CircBuffer is non-copyable.
 */
class CircBuffer									 
{
public:
	/**
	 * @brief Creates a circular buffer with capacity for @p size floats.
	 * @param[in] size Buffer capacity in elements (default: `1`).
	 */
	CircBuffer(int size=1);
	/** @brief Destroys the circular buffer and frees its memory. */
	~CircBuffer();
	/** @brief Resets read/write pointers and fills the buffer with zeros. */
	void Reset();
	/**
	 * @brief Writes @p n elements from @p d into the buffer.
	 * @param[in] d Source data `d[0..n-1]`.
	 * @param[in] n Number of elements to write.
	 * @return `true` on success, or `false` on overflow (buffer left unchanged).
	 */
	bool Write(float* d, int n);
	/**
	 * @brief Reads @p n elements into @p d and advances the read pointer.
	 * @param[out] d Destination buffer `d[0..n-1]`.
	 * @param[in]  n Number of elements to read.
	 * @return `true` on success, or `false` on underflow/overflow (no action taken).
	 */
	bool Read(float* d, int n);
	/**
	 * @brief Reads @p n elements at @p offset behind the current read pointer without advancing it.
	 * @param[out] d      Destination buffer `d[0..n-1]`.
	 * @param[in]  n      Number of elements to read.
	 * @param[in]  offset Read offset relative to the current read pointer.
	 * @return `true` on success, or `false` if out of range (no action taken).
	 */
	bool ReadPassive(float* d, int n, int offset);
	/** @brief Returns the maximum number of elements currently available to read without error. */
	int GetReadSize();
	/** @brief Returns the maximum number of elements currently available to write without overflow. */
	int GetWriteSize();
private:											
	float* data;									// buffer memory
	int wptr;										// write pointer
	int rptr;										// read pointer
	int bsize;										// buffer size
	CircBuffer& operator = (const CircBuffer& src);
	CircBuffer(const CircBuffer& src);
};

}	// end library specific namespace

#endif
