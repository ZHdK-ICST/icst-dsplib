/**
 * @file AudioAnalysis.h
 * @brief Signal analysis routines with focus on audio (spectral, cepstral, LPC, adaptation, features, resynthesis).
 *
 * This code is part of the ICST DSP Library. It is released under the
 * 2-clause BSD license.
 * Copyright (c) 2008-2010, Zurich University of the Arts, Beat Frei.
 * Copyright (c) 2011-2026, Zurich University of the Arts, Stefano Papetti.
 * All rights reserved.
 */

#ifndef _ICST_DSPLIB_AUDIOANALYSIS_INCLUDED
#define _ICST_DSPLIB_AUDIOANALYSIS_INCLUDED

namespace icstdsp {		// begin library specific namespace

/**
 * @brief Static collection of audio signal analysis and sinusoidal resynthesis methods.
 */
class AudioAnalysis
{
public:
/** @name Spectral Analysis
 *  @{
 */

/**
 * @brief High-resolution spectral analysis using time-frequency reassignment.
 * @param[in,out] d    Input signal `d[0..size-1]`; overwritten with the complex half spectrum
 *                     of the windowed signal `{re0, im0, re1, im1, ..., re_{size/2-1}, im_{size/2-1}}`.
 * @param[out]    freq Optional (`NULL` to skip). `freq[0..size/2-1]` receives reassigned bin
 *                     frequencies as a fraction of the sample rate; `freq[size/2..size-1]` is undefined.
 * @param[out]    amp  Optional (`NULL` to skip). `amp[0..size/2-1]` receives reassigned peak
 *                     amplitudes (`0` for non-peak bins); `amp[size/2..size-1]` is undefined.
 * @param[out]    time Optional (`NULL` to skip). `time[0..size/2-1]` receives reassigned time
 *                     positions relative to window center as a fraction of @p size in `[-0.5, 0.5]`;
 *                     `time[size/2..size-1]` is undefined.
 * @param[in]     size Block length (power of 2 greater than 1).
 * @param[in]     w    Symmetric window `w[0..size]` as passed to prespec().
 * @param[in]     dw   Differentiated window `dw[0..size]` obtained from prespec().
 * @param[in]     rw   Time-ramped window `rw[0..size]` obtained from prespec().
 * @param[out]    temp Workspace buffer `temp[0..size-1]` (initialization not required).
 * @param[in]     aic  Amplitude interpolation coefficients `aic[0..3]` obtained from prespec().
 * @note Time reassignment yields the energy barycenter of the *windowed* input, so a wide pulse
 *       is located accurately only if it falls within a flat region of the window.
 */
static void spec(float* d, float* freq, float* amp, float* time, int size,
				 float* w, float* dw, float* rw, float* temp, float* aic);

/**
 * @brief Precomputes window derivatives and interpolation coefficients for spec().
 * @param[in]  w    Symmetric window function `w[0..size]`.
 * @param[out] dw   Differentiated window `dw[0..size]`.
 * @param[out] rw   Time-ramped window `rw[0..size]`.
 * @param[out] aic  Amplitude interpolation coefficients `aic[0..3]`.
 * @param[in]  size Block length to analyze with spec().
 */
static void prespec(float* w, float* dw, float* rw, float* aic, int size);

/** @} */

/** @name Analysis by Decomposition to Arbitrary Functions
 *  @{
 */

/**
 * @brief Approximates a signal as a weighted sum of dictionary atoms using Matching Pursuit.
 *
 * Computes `data ~ sum(i = 0..elements-1) weight[i] * atom(idx[i])`.
 *
 * @param[out]    weight   Atom weights `weight[0..elements-1]`.
 * @param[out]    idx      Selected atom indices `idx[0..elements-1]`.
 * @param[in]     elements Number of decomposition terms to extract.
 * @param[in]     dict     Dictionary `dict[atoms * size]` laid out as `{atom0[size], ..., atom_{atoms-1}[size]}`.
 *                         **All atoms must have L2-norm equal to 1.**
 * @param[in]     atoms    Number of atoms in @p dict.
 * @param[in,out] data     Input signal `data[0..size-1]`; overwritten with the residual.
 * @param[in]     size     Signal and atom length.
 * @note Faster with both @p data and @p dict 16-byte aligned and @p size a multiple of 4.
 */
static void matchingpursuit(float* weight, int* idx, int elements,
							float* dict, int atoms, float* data, int size);

/**
 * @brief Returns the required `float` workspace length for the real-time-safe matchingpursuit() overload.
 * @param[in] atoms Number of atoms in the dictionary.
 * @return Required number of `float` elements in @p work (`atoms`, or `0` if `atoms <= 0`).
 */
static int matchingpursuit_worksize(int atoms);

/**
 * @brief Real-time-safe Matching Pursuit using a caller-supplied scratch buffer (no heap allocation).
 * @param[out]    weight   Atom weights `weight[0..elements-1]`.
 * @param[out]    idx      Selected atom indices `idx[0..elements-1]`.
 * @param[in]     elements Number of decomposition terms to extract.
 * @param[in]     dict     Dictionary `dict[atoms * size]` with unit L2-norm atoms.
 * @param[in]     atoms    Number of atoms in @p dict.
 * @param[in,out] data     Input signal `data[0..size-1]`; overwritten with the residual.
 * @param[in]     size     Signal and atom length.
 * @param[out]    work     Caller-supplied scratch buffer of at least matchingpursuit_worksize(@p atoms) floats.
 * @note Faster with both @p data and @p dict 16-byte aligned and @p size a multiple of 4.
 */
static void matchingpursuit(float* weight, int* idx, int elements,
							float* dict, int atoms, float* data, int size,
							float* work);

/** @} */

/** @name Cepstral Analysis
 *  @{
 */

/**
 * @brief Computes the real lower-half cepstrum from a lower-half magnitude spectrum.
 * @param[in,out] d    Input magnitude lower-half spectrum `d[0..size]`; overwritten with the real lower-half cepstrum.
 * @param[in]     size Transform half-size (power of 2 greater than 1).
 */
static void magspectorceps(float* d, int size);

/**
 * @brief Reconstructs a lower-half magnitude spectrum from a real lower-half cepstrum.
 * @param[in,out] d    Input real lower-half cepstrum `d[0..size]`; overwritten with the magnitude lower-half spectrum.
 * @param[in]     size Transform half-size (power of 2 greater than 1).
 */
static void rcepstomagspec(float* d, int size);

/**
 * @brief Computes Mel-Frequency Cepstral Coefficients (MFCC) from a power or magnitude spectrum.
 *
 * Accepts a power spectrum (mathematically more conclusive) or magnitude spectrum (per ETSI ES 201108).
 *
 * @param[in]  d     Lower-half power or magnitude spectrum `d[0..size]`.
 * @param[out] c     Computed MFCC vector `c[0..cofs-1]`.
 * @param[in]  size  Spectrum half-size (highest bin index).
 * @param[in]  bands Number of Mel filter bands (default: 23).
 * @param[in]  cofs  Number of cepstral coefficients to output (default: 13).
 * @param[in]  fs    Sample rate in Hz (default: 44100).
 * @param[in]  fmax  Highest analysis frequency in Hz (default: 8000).
 * @param[in]  fmin  Lowest analysis frequency in Hz (default: 64).
 * @note Typical frame setup: 25 ms duration, 50% overlap, Hamming window.
 */
static void spectomfcc(float* d, float* c, int size, int bands=23, int cofs=13,
					   float fs=44100, float fmax=8000, float fmin=64);

/**
 * @brief Returns the required `int` workspace length for the real-time-safe spectomfcc() overload.
 * @param[in] bands Number of Mel filter bands.
 * @return Required number of `int` elements in @p iwork (`bands + 2`, or `0` if `bands <= 0`).
 */
static int spectomfcc_iworksize(int bands);

/**
 * @brief Returns the required `float` workspace length for the real-time-safe spectomfcc() overload.
 * @param[in] bands Number of Mel filter bands.
 * @return Required number of `float` elements in @p fwork (`bands`, or `0` if `bands <= 0`).
 */
static int spectomfcc_fworksize(int bands);

/**
 * @brief Real-time-safe MFCC computation using caller-supplied scratch buffers (no heap allocation).
 * @param[in]  d     Lower-half power or magnitude spectrum `d[0..size]`.
 * @param[out] c     Computed MFCC vector `c[0..cofs-1]`.
 * @param[in]  size  Spectrum half-size (highest bin index).
 * @param[in]  bands Number of Mel filter bands.
 * @param[in]  cofs  Number of cepstral coefficients to output.
 * @param[in]  fs    Sample rate in Hz.
 * @param[in]  fmax  Highest analysis frequency in Hz.
 * @param[in]  fmin  Lowest analysis frequency in Hz.
 * @param[out] iwork Caller-supplied integer scratch buffer of at least spectomfcc_iworksize(@p bands) ints.
 * @param[out] fwork Caller-supplied float scratch buffer of at least spectomfcc_fworksize(@p bands) floats.
 * @note Typical frame setup: 25 ms duration, 50% overlap, Hamming window.
 */
static void spectomfcc(float* d, float* c, int size, int bands, int cofs,
					   float fs, float fmax, float fmin,
					   int* iwork, float* fwork);

/** @} */

/** @name Linear Prediction
 *  Example workflow:
 *  @code
 *  const int order = 10;
 *  double a[order + 1], k[order];
 *  float rm[order + 1], c[order];
 *  BlkDsp::set(c, 0, order);
 *  BlkDsp::bacorr(rm, inputdata, order + 1, 1000);
 *  cpx result = AudioAnalysis::lpdurbin(a, k, rm, order);
 *  if (result.re == 1.0f) { // handle unstable solution (never occurs with biased autocorrelation) }
 *  AudioAnalysis::lpanalyze(inputdata, c, a, 1000, order);
 *  @endcode
 *  @{
 */

/**
 * @brief Levinson-Durbin recursion solving `rm[] * a[1..] = [err, 0, ..., 0]` for LPC and reflection coefficients.
 * @param[out] a     Linear prediction coefficients `a[0..order]`.
 * @param[out] k     Reflection coefficients `k[0..order-1]`.
 * @param[in]  rm    Biased autocorrelation `rm[0..order]` (e.g., from BlkDsp::bacorr()).
 * @param[in]  order Predictor order.
 * @return `cpx` where `re` is the maximum absolute reflection coefficient (`1.0f` if unstable)
 *         and `im` is the residual-to-input energy ratio.
 * @note Using biased autocorrelation guarantees a stable predictor that performs similarly to Burg
 *       and covariance methods when the input is longer than `20 * order` and Hamming/Hann windowed.
 */
static cpx lpdurbin(double* a, double* k, float* rm, int order);

/**
 * @brief Computes the LPC residual from an input signal.
 * @param[in,out] d     Input signal `d[0..size-1]`; overwritten with the residual signal.
 * @param[in,out] c     Block continuation data `c[0..order-1]` (zero-initialize before the first call).
 * @param[in]     a     Linear prediction coefficients `a[0..order]`.
 * @param[in]     size  Number of samples.
 * @param[in]     order Predictor order.
 */
static void lpanalyze(float* d, float* c, double* a, int size, int order);

/**
 * @brief Returns the required `float` workspace length for the real-time-safe lpanalyze() overload.
 * @param[in] order Predictor order.
 * @return Required number of `float` elements in @p work (`2 * order + 1`, or `0` if `order <= 0`).
 */
static int lpanalyze_worksize(int order);

/**
 * @brief Real-time-safe LPC residual analysis using a caller-supplied scratch buffer (no heap allocation).
 * @param[in,out] d     Input signal `d[0..size-1]`; overwritten with the residual signal.
 * @param[in,out] c     Block continuation data `c[0..order-1]` (zero-initialize before the first call).
 * @param[in]     a     Linear prediction coefficients `a[0..order]`.
 * @param[in]     size  Number of samples.
 * @param[in]     order Predictor order.
 * @param[out]    work  Caller-supplied scratch buffer of at least lpanalyze_worksize(@p order) floats.
 */
static void lpanalyze(float* d, float* c, double* a, int size, int order,
					  float* work);

/**
 * @brief Restores the original signal from an LPC residual using a direct-form all-pole IIR filter.
 * @param[in,out] d     Input LPC residual `d[0..size-1]`; overwritten with the reconstructed signal.
 * @param[in,out] c     Block continuation data `c[0..order-1]` (zero-initialize before the first call).
 * @param[in]     a     Linear prediction coefficients `a[0..order]`.
 * @param[in]     size  Number of samples.
 * @param[in]     order Predictor order.
 * @note Anti-denormal scheme sets output elements with `|value| < 1e-15` to zero.
 */
static void lpdsynth(float* d, double* c, double* a, int size, int order);

/**
 * @brief Restores the original signal from an LPC residual using a static lattice all-pole IIR filter.
 * @param[in,out] d     Input LPC residual `d[0..size-1]`; overwritten with the reconstructed signal.
 * @param[in,out] c     Block continuation data `c[0..order-1]` (zero-initialize before the first call).
 * @param[in]     k     Reflection coefficients `k[0..order-1]`.
 * @param[in]     size  Number of samples.
 * @param[in]     order Predictor order.
 * @note Anti-denormal scheme sets output elements with `|value| < 1e-15` to zero.
 */
static void lplsynth(float* d, double* c, double* k, int size, int order);

/**
 * @brief Restores the original signal from an LPC residual using a lattice all-pole IIR filter with linearly gliding reflection coefficients.
 * @param[in,out] d      Input LPC residual `d[0..size-1]`; overwritten with the reconstructed signal.
 * @param[in,out] c      Block continuation data `c[0..order-1]` (zero-initialize before the first call).
 * @param[in]     kstart Reflection coefficients `kstart[0..order-1]` at `d[0]`.
 * @param[in]     kend   Reflection coefficients `kend[0..order-1]` at `d[size-1]`.
 * @param[in]     size   Number of samples.
 * @param[in]     order  Predictor order.
 * @note Anti-denormal scheme sets output elements with `|value| < 1e-15` to zero.
 */
static void lplsynth(float* d, double* c, double* kstart, double* kend,
					 int size, int order);

/**
 * @brief Returns the required `double` workspace length for the real-time-safe gliding lplsynth() overload.
 * @param[in] order Predictor order.
 * @return Required number of `double` elements in @p work (`2 * order`, or `0` if `order <= 0`).
 */
static int lplsynth_worksize(int order);

/**
 * @brief Real-time-safe gliding lattice LPC synthesis using a caller-supplied scratch buffer (no heap allocation).
 * @param[in,out] d      Input LPC residual `d[0..size-1]`; overwritten with the reconstructed signal.
 * @param[in,out] c      Block continuation data `c[0..order-1]` (zero-initialize before the first call).
 * @param[in]     kstart Reflection coefficients `kstart[0..order-1]` at `d[0]`.
 * @param[in]     kend   Reflection coefficients `kend[0..order-1]` at `d[size-1]`.
 * @param[in]     size   Number of samples.
 * @param[in]     order  Predictor order.
 * @param[out]    work   Caller-supplied scratch buffer of at least lplsynth_worksize(@p order) doubles.
 * @note Anti-denormal scheme sets output elements with `|value| < 1e-15` to zero.
 */
static void lplsynth(float* d, double* c, double* kstart, double* kend,
					 int size, int order, double* work);

/**
 * @brief Converts even-order LPC coefficients to ascending Line Spectral Frequencies (LSFs).
 * @param[out] f     Ascending LSFs `f[0..order-1]` as fractions of the sample rate.
 * @param[in]  a     Linear prediction coefficients `a[0..order]`.
 * @param[in]  order Even predictor order.
 * @param[in]  grid  Number of search grid bins (power of 2 larger than `4 * order + 4`; default: 1024).
 * @return @c true on success, or @c false if frequencies cannot be separated on the given grid.
 * @note Frequencies can be separated if they are at least `2 * fs / grid` apart.
 */
static bool lpctolsf(float* f, double* a, int order, int grid = 1024); 

/**
 * @brief Returns the required `float` workspace length for the real-time-safe lpctolsf() overload.
 * @param[in] order Even predictor order.
 * @param[in] grid  Search grid size (default: 1024).
 * @return Required number of `float` elements in @p work (`2 * nexthipow2(max(grid, order/2 + 1))`, or `0` if `order < 2`).
 */
static int lpctolsf_worksize(int order, int grid = 1024);

/**
 * @brief Real-time-safe conversion of even-order LPC coefficients to ascending LSFs (no heap allocation).
 * @param[out] f     Ascending LSFs `f[0..order-1]` as fractions of the sample rate.
 * @param[in]  a     Linear prediction coefficients `a[0..order]`.
 * @param[in]  order Even predictor order.
 * @param[in]  grid  Number of search grid bins (power of 2 larger than `4 * order + 4`).
 * @param[out] work  Caller-supplied scratch buffer of at least lpctolsf_worksize(@p order, @p grid) floats.
 * @return @c true on success, or @c false if frequencies cannot be separated on the given grid.
 * @note Frequencies can be separated if they are at least `2 * fs / grid` apart.
 */
static bool lpctolsf(float* f, double* a, int order, int grid, float* work);

/**
 * @brief Restores the original signal from an even-order LPC residual using static LSFs.
 * @param[in,out] d     Input LPC residual `d[0..size-1]`; overwritten with the reconstructed signal.
 * @param[in]     f     Line spectral frequencies `f[0..order-1]`.
 * @param[in,out] c     Block continuation data `c[0..2*order]` (zero-initialize before the first call).
 * @param[in]     size  Number of samples.
 * @param[in]     order Even predictor order.
 * @note Anti-denormal scheme sets output elements with `|value| < 1e-15` to zero.
 */
static void lpssynth(float* d, float* f, double* c, int size, int order);

/**
 * @brief Restores the original signal from an even-order LPC residual using linearly gliding LSFs.
 * @param[in,out] d      Input LPC residual `d[0..size-1]`; overwritten with the reconstructed signal.
 * @param[in]     fstart Line spectral frequencies `fstart[0..order-1]` at `d[0]`.
 * @param[in]     fend   Line spectral frequencies `fend[0..order-1]` at `d[size-1]`.
 * @param[in,out] c      Block continuation data `c[0..2*order]` (zero-initialize before the first call).
 * @param[in]     size   Number of samples.
 * @param[in]     order  Even predictor order.
 * @note Anti-denormal scheme sets output elements with `|value| < 1e-15` to zero.
 */
static void lpssynth(float* d, float* fstart, float* fend, double* c,
					 int size, int order);

/**
 * @brief Returns the required `double` workspace length for the real-time-safe lpssynth() overloads.
 * @param[in] order Even predictor order.
 * @return Required number of `double` elements in @p work (`6 * order`, or `0` if `order < 2`).
 * @note Covers both static and gliding lpssynth() overloads across scalar and SSE2 builds with no alignment constraints.
 */
static int lpssynth_worksize(int order);

/**
 * @brief Real-time-safe static LSF LPC synthesis using a caller-supplied scratch buffer (no heap allocation).
 * @param[in,out] d     Input LPC residual `d[0..size-1]`; overwritten with the reconstructed signal.
 * @param[in]     f     Line spectral frequencies `f[0..order-1]`.
 * @param[in,out] c     Block continuation data `c[0..2*order]` (zero-initialize before the first call).
 * @param[in]     size  Number of samples.
 * @param[in]     order Even predictor order.
 * @param[out]    work  Caller-supplied scratch buffer of at least lpssynth_worksize(@p order) doubles (minimum `order` doubles).
 * @note Anti-denormal scheme sets output elements with `|value| < 1e-15` to zero.
 */
static void lpssynth(float* d, float* f, double* c, int size, int order,
					 double* work);

/**
 * @brief Real-time-safe gliding LSF LPC synthesis using a caller-supplied scratch buffer (no heap allocation).
 * @param[in,out] d      Input LPC residual `d[0..size-1]`; overwritten with the reconstructed signal.
 * @param[in]     fstart Line spectral frequencies `fstart[0..order-1]` at `d[0]`.
 * @param[in]     fend   Line spectral frequencies `fend[0..order-1]` at `d[size-1]`.
 * @param[in,out] c      Block continuation data `c[0..2*order]` (zero-initialize before the first call).
 * @param[in]     size   Number of samples.
 * @param[in]     order  Even predictor order.
 * @param[out]    work   Caller-supplied scratch buffer of at least lpssynth_worksize(@p order) doubles.
 * @note Anti-denormal scheme sets output elements with `|value| < 1e-15` to zero.
 */
static void lpssynth(float* d, float* fstart, float* fend, double* c,
					 int size, int order, double* work);

/** @} */

/** @name Adaptation
 *  @{
 */

/**
 * @brief Normalized Least Mean Squares (NLMS) adaptive filter minimizing `e = y_est(x) - y`.
 * @param[out]    e     Error signal `e[0..size-1]`.
 * @param[in]     x     Source input signal `x[0..size-1]`.
 * @param[in]     y     Reference signal `y[0..size-1]`.
 * @param[in,out] h     Filter coefficients `h[0..order]` (zero-initialize before the first call).
 * @param[in,out] c     Block continuation data `c[0..order-1]` (zero-initialize before the first call).
 * @param[in]     size  Number of samples.
 * @param[in]     order Filter order.
 * @param[in]     mu    Adaptation rate in `0` (no adaptation) .. `1.0f` (fastest stable; default: `1.0f`).
 */
static void nlms(float* e, float* x, float* y, float* h, float* c,
				 int size, int order, float mu=1.0f);

/**
 * @brief Tracking quadrature demodulator based on a Costas loop.
 *
 * Frequencies and bandwidths are specified as fractions of the sample rate; phase is in `[0, 2*pi]`.
 *
 * @param[in]     d      Modulated input signal `d[0..size-1]`.
 * @param[out]    r      Demodulated interleaved quadrature signal `r[0..2*size-1] = {I0, Q0, I1, Q1, ...}`.
 * @param[in]     size   Number of samples.
 * @param[in]     tbw    Tracking bandwidth (carrier frequency tracking speed).
 * @param[in]     dbw    Demodulation bandwidth (phase tracking speed; internally clamped to `>= 2 * tbw`).
 * @param[in,out] fstart Start carrier frequency (updated on return for continuous blocks).
 * @param[in,out] pstart Start carrier phase in radians `[0, 2*pi]` (updated on return).
 * @param[in,out] c      Block continuation data `c[0..1]` (zero-initialize before the first call).
 * @note Anti-denormal scheme enforces a minimum output amplitude of ~`1e-15`.
 */
static void costas(float* d, float* r, int size, float tbw, float dbw,
					float &fstart, float &pstart, float* c);	

/** @} */

/** @name Feature Extraction
 *  @{
 */

/**
 * @brief Attack/release envelope follower.
 * @param[in]     d     Input audio signal `d[0..size-1]`.
 * @param[out]    r     Output envelope `r[0..size-1]`.
 * @param[in,out] c     Continuation state (initialize to `0` before the first call).
 * @param[in]     size  Number of samples.
 * @param[in]     atime Attack time constant in sampling intervals (default: `200.0f`).
 * @param[in]     rtime Release time constant in sampling intervals (default: `2000.0f`).
 * @param[in]     type  Detector type: `0` absolute value, `1` power, `2` RMS (default: `0`).
 * @note Anti-denormal scheme imposes a lower limit of `1e-15` on output values.
 */
static void envelope(float* d, float* r, float &c, int size, 
					 float atime=200.0f, float rtime=2000.0f, int type=0);

/**
 * @brief Legacy envelope follower variant (retained for backward compatibility; prefer envelope()).
 * @param[in]     d     Input audio signal `d[0..size-1]`.
 * @param[out]    r     Output envelope `r[0..size-1]`.
 * @param[in,out] c     Continuation state (initialize to `0` before the first call).
 * @param[in]     size  Number of samples.
 * @param[in]     atime Attack time constant in sampling intervals (default: `200.0f`).
 * @param[in]     rtime Release time constant in sampling intervals (default: `2000.0f`).
 * @param[in]     type  Detector type: `0` absolute value, `1` power, `2` RMS (default: `0`).
 */
static void oldenvelope(float* d, float* r, float &c, int size, 
					 float atime=200.0f, float rtime=2000.0f, int type=0);

/**
 * @brief Fundamental frequency (F0) and tonality detector based on normalized autocorrelation.
 * @param[in] d    Input audio signal `d[0..size-1]`.
 * @param[in] size Number of samples.
 * @param[in] type Normalization scheme (default: `2`):
 *                 - `0`: McLeod/Wyvill (intended for musical applications)
 *                 - `1`: Cauchy-Schwarz inequality (mathematical fundamental)
 *                 - `2`: Biased Cauchy-Schwarz inequality (tunable compromise)
 *                 - `3`: YIN (originally optimized for speech)
 * @return `cpx` where `re` is the fundamental frequency as a fraction of the sample rate and
 *         `im` is the tonality measure in `0` (untuned) .. `1.0f` (purely harmonic).
 * @note Accuracy of the tonality measure does not depend on a correct fundamental estimate.
 */
static cpx fundamental(float* d, int size, int type=2);

/**
 * @brief Returns the required `float` workspace length for the real-time-safe fundamental() overload.
 * @param[in] size Number of input samples.
 * @return Required number of `float` elements in @p work (`nexthipow2(2 * size) + 2 * (size / 2)`, or `0` if `size < 4`).
 */
static int fundamental_worksize(int size);

/**
 * @brief Real-time-safe fundamental frequency (F0) and tonality detector using a caller-supplied scratch buffer (no heap allocation).
 * @param[in]  d    Input audio signal `d[0..size-1]`.
 * @param[in]  size Number of samples.
 * @param[in]  type Normalization scheme (`0` McLeod/Wyvill, `1` Cauchy-Schwarz, `2` biased Cauchy-Schwarz, `3` YIN).
 * @param[out] work Caller-supplied scratch buffer of at least fundamental_worksize(@p size) floats.
 * @return `cpx` where `re` is the fundamental frequency as a fraction of the sample rate and
 *         `im` is the tonality measure in `0..1.0f` (`{0, 0}` on silent, DC-only, or tiny buffers).
 * @note Accuracy of the tonality measure does not depend on a correct fundamental estimate.
 */
static cpx fundamental(float* d, int size, int type, float* work);

/**
 * @brief Verifies an estimated fundamental frequency against a high-resolution peak spectrum.
 * @param[in] amp  Reassigned amplitude spectrum `amp[0..size-1]` obtained from spec().
 * @param[in] size Spectrum length.
 * @param[in] fo   Fundamental frequency estimate as a fraction of the sample rate (e.g., from fundamental()).
 * @return Spectral bin index `i` (indexing `freq[i]`, `amp[i]`) of the verified fundamental.
 */
static int fundverify(float* amp, int size, float fo);

/**
 * @brief Extracts harmonic spectral bin indices and estimates inharmonicity.
 * @param[out] idx  Output bin indices `idx[0..hms-1]` into @p amp and @p freq (e.g., `freq[idx[0]]` is F0).
 * @param[in]  hms  Number of harmonics to extract.
 * @param[in]  amp  Reassigned amplitude spectrum `amp[0..size-1]` from spec().
 * @param[in]  freq Reassigned frequency spectrum `freq[0..size-1]` from spec().
 * @param[in]  size Spectrum length.
 * @param[in]  fo   Fundamental frequency as a fraction of the sample rate (e.g., from fundamental()).
 * @return Inharmonicity coefficient `J` modeling the n-th partial frequency as `fn = n * fo * (1 + J * (n^2 - 1))`.
 */
static float harmonics(int* idx, int hms, float* amp, float* freq,
						int size, float fo);

/**
 * @brief Estimates the zero-crossing rate of a signal.
 * @param[in]     d    Input audio signal `d[0..size-1]`.
 * @param[in,out] c    Continuation state (initialize to `0` before the first call).
 * @param[in]     size Number of samples.
 * @return Estimated number of zero crossings per sample (`0` if no estimate was made).
 */
static float zerocross(float* d, float &c, int size);

/**
 * @brief Computes spectral flatness within a frequency band.
 * @param[in] d    Lower-half power spectrum `d[0..size-1]`.
 * @param[in] size Number of spectrum bins.
 * @param[in] f1   Lower band limit frequency as a fraction of the sample rate.
 * @param[in] f2   Upper band limit frequency as a fraction of the sample rate.
 * @return Spectral flatness in `0` (pure oscillations) .. `1` (white noise).
 */
static float spectralflatness(float* d, int size, float f1, float f2);

/**
 * @brief Computes the upper cutoff frequency of a power spectrum.
 * @param[in] d    Lower-half power spectrum `d[0..size-1]`.
 * @param[in] size Number of spectrum bins.
 * @param[in] pth  Accumulated power threshold (`0.5` for 1st-order lowpass cutoff, `0.95` for perceived upper band limit).
 * @return Upper cutoff frequency as a fraction of the sample rate.
 */
static float ufc(float* d, int size, float pth=0.95);

/**
 * @brief Computes the lower cutoff frequency of a power spectrum.
 * @param[in] d    Lower-half power spectrum `d[0..size-1]`.
 * @param[in] size Number of spectrum bins.
 * @param[in] pth  Accumulated power threshold (`0.5` for 1st-order highpass cutoff, `0.95` for perceived lower band limit).
 * @return Lower cutoff frequency as a fraction of the sample rate.
 */
static float lfc(float* d, int size, float pth=0.95);

/**
 * @brief Computes power-independent spectral flux between consecutive frames.
 * @param[in]     d    Input half spectrum `d[0..size-1]` (magnitude spectrum for balanced inclusion of
 *                     weaker components, or power spectrum so strong components dominate).
 * @param[in,out] c    Continuation data `c[0..size-1]` (zero-initialize before the first call).
 * @param[in]     size Number of spectrum bins.
 * @return Spectral difference measure in `0` (identical) .. `1` (maximally different).
 */
static float spectralflux(float* d, float* c, int size);

/**
 * @brief Amplitude-based attack transient detector (all times in sampling intervals).
 * @param[in]     d       Input audio signal `d[0..size-1]`.
 * @param[out]    r       Positive transientness measure `r[0..size-1]` (`> 1` indicates a transient).
 * @param[in,out] c       Continuation data `c[0..2]` (zero-initialize before the first call).
 * @param[in]     size    Number of samples.
 * @param[in]     mintime Minimum rise time (reduced sensitivity for shorter rise times; default: `0`).
 * @param[in]     maxtime Maximum rise time (reduced sensitivity for longer rise times; default: `50.0f`).
 * @param[in]     rtime   Dead time after a detected transient (default: `1000.0f`).
 * @param[in]     th      Amplitude threshold below which detection is inhibited (default: `0.001f`).
 */
static void transamp(float* d, float* r, float* c, int size, float mintime=0,
					float maxtime=50.0f, float rtime=1000.0f, float th=0.001f);

/**
 * @brief Spectrum-based general transient detector (reacts to both amplitude and spectral changes).
 * @param[in]     d    Input magnitude half spectrum `d[0..size-1]`.
 * @param[in,out] c    Continuation data `c[0..size-1]` (zero-initialize before the first call).
 * @param[in]     size Number of spectrum bins.
 * @return Positive transientness measure (`> 1` indicates a transient).
 */
static float transspec(float* d, float* c, int size);

/**
 * @brief Sinusoidal partial tracker after McAulay and Quatieri.
 *
 * Tracks are ordered by ascending frequency (higher index = higher frequency).
 *
 * @param[out]    trkidx  Bin indices `trkidx[0..tracks-1]` into @p freq and @p amp
 *                        (e.g., `freq[trkidx[2]]` is the frequency of track 2).
 * @param[out]    trklink Track linkage `trklink[0..tracks-1]` giving the previous frame's track index
 *                        for each current track (`-1` indicates a newly born track).
 * @param[in,out] tracks  Number of active tracks (initialize to `0` before the first call; updated on return).
 * @param[in]     freq    Reassigned frequencies `freq[0..size-1]` obtained from spec().
 * @param[in]     amp     Reassigned amplitudes `amp[0..size-1]` obtained from spec().
 * @param[in,out] c       Continuation data `c[0..size]` (zero-initialize before the first call).
 * @param[in]     size    Spectrum length.
 * @note Maximum possible tracks is `size / 2`; allocate at least `size / 2` entries for @p trkidx and @p trklink.
 */
static void mqtracks(	int* trkidx, int* trklink, int& tracks,
						float* freq, float* amp, float* c, int size	);

/**
 * @brief Returns the required `int` workspace length for the real-time-safe mqtracks() overload.
 * @param[in] size Spectrum length.
 * @return Required number of `int` elements in @p work (`size / 2`, or `0` if `size < 2`).
 */
static int mqtracks_worksize(int size);

/**
 * @brief Real-time-safe McAulay-Quatieri sinusoidal partial tracker using a caller-supplied scratch buffer (no heap allocation).
 * @param[out]    trkidx  Bin indices `trkidx[0..tracks-1]` into @p freq and @p amp.
 * @param[out]    trklink Track linkage `trklink[0..tracks-1]` (`-1` for newly born tracks).
 * @param[in,out] tracks  Number of active tracks (initialize to `0` before the first call; updated on return).
 * @param[in]     freq    Reassigned frequencies `freq[0..size-1]` obtained from spec().
 * @param[in]     amp     Reassigned amplitudes `amp[0..size-1]` obtained from spec().
 * @param[in,out] c       Continuation data `c[0..size]` (zero-initialize before the first call).
 * @param[in]     size    Spectrum length.
 * @param[out]    work    Caller-supplied integer scratch buffer of at least mqtracks_worksize(@p size) ints.
 * @note Maximum possible tracks is `size / 2`; allocate at least `size / 2` entries for @p trkidx and @p trklink.
 */
static void mqtracks(	int* trkidx, int* trklink, int& tracks,
						float* freq, float* amp, float* c, int size,
						int* work	);

/** @} */

/** @name Resynthesis
 *  @{
 */

/**
 * @brief Adds a time-varying cosine wave matching frequencies and phases at both endpoints (cubic phase interpolation).
 *
 * Amplitude changes linearly; the endpoint (`d[size]`) is excluded for seamless concatenation of consecutive segments.
 *
 * @param[in,out] d    Audio buffer `d[0..size-1]` to accumulate into.
 * @param[in]     size Segment length in samples.
 * @param[in]     fs   Start frequency at `d[0]` as a fraction of the sample rate.
 * @param[in]     fe   End frequency at hypothetical `d[size]` as a fraction of the sample rate.
 * @param[in]     as   Start amplitude at `d[0]`.
 * @param[in]     ae   End amplitude at hypothetical `d[size]`.
 * @param[in]     ps   Start phase at `d[0]` in radians (need not be unwrapped).
 * @param[in]     pe   End phase at hypothetical `d[size]` in radians (need not be unwrapped).
 */
static void mqsyn(float* d, int size, float fs, float fe, float as, float ae,
				  float ps, float pe);

/**
 * @brief Adds a time-varying cosine wave matching frequencies at both endpoints and start phase (quadratic phase).
 *
 * End phase is the integral of the linearly interpolated frequency; amplitude changes linearly;
 * the endpoint (`d[size]`) is excluded for seamless concatenation of consecutive segments.
 *
 * @param[in,out] d    Audio buffer `d[0..size-1]` to accumulate into.
 * @param[in]     size Segment length in samples.
 * @param[in]     fs   Start frequency at `d[0]` as a fraction of the sample rate.
 * @param[in]     fe   End frequency at hypothetical `d[size]` as a fraction of the sample rate.
 * @param[in]     as   Start amplitude at `d[0]`.
 * @param[in]     ae   End amplitude at hypothetical `d[size]`.
 * @param[in]     ps   Start phase at `d[0]` in radians (need not be unwrapped).
 * @return Start phase (in radians) for the next contiguous segment.
 */
static float mqsyn(float* d, int size, float fs, float fe, float as, float ae,
				   float ps);

/** @} */
};

}	// end library specific namespace

#endif

