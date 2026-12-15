/**
 * @file SpecMath.h
 * @brief Signal-processing mathematical routines: fast approximations, special functions,
 *        polynomials, interpolation, ODE integration, and analog/digital filter design.
 *
 * Polynomials are represented as `sum(i = 0..d) c[i] * x^i` with real coefficients `c[0..d]`
 * unless noted otherwise.
 *
 * This code is part of the ICST DSP Library. It is released under the
 * 2-clause BSD license.
 * Copyright (c) 2008-2010, Zurich University of the Arts, Beat Frei.
 * Copyright (c) 2011-2026, Zurich University of the Arts, Stefano Papetti.
 * All rights reserved.
 */

#ifndef _ICST_DSPLIB_SPECMATH_INCLUDED
#define _ICST_DSPLIB_SPECMATH_INCLUDED

namespace icstdsp {		// begin library specific namespace

/**
 * @brief Static collection of specialized mathematical and filter-design routines.
 */
class SpecMath
{
public:
/** @name Functions
 *  @{
 */

/**
 * @brief Quick-and-dirty @c atan2(y, x) approximation (scalar).
 *
 * Suitable as a smooth nonlinearity where unlimited inputs must be bounded by a function
 * differentiable everywhere within a half-plane.
 *
 * @param[in] y Ordinate.
 * @param[in] x Abscissa.
 * @return Approximate `atan2(y, x)` (absolute error `< 0.072`).
 */
static float qdatan2f(float y, float x);

/**
 * @brief Quick-and-dirty @c atan2(y, x) approximation (4-element quad version).
 * @param[in]     y Four ordinate values `y[0..3]`.
 * @param[in,out] x Four abscissa values `x[0..3]`; overwritten with `qdatan2f(y[i], x[i])`.
 * @note Absolute error `< 0.072`.
 */
static void qdatan2f(float* y, float* x);

/**
 * @brief Quick-and-dirty @c tanh(x) approximation (scalar).
 *
 * Offers a compromise of shape, derivative shape, and asymptotic behavior for smooth limiting.
 *
 * @param[in] x Input value.
 * @return Approximate `tanh(x)` (abs error `< 0.0034` SSE, `< 0.029` scalar).
 */
static float qdtanh(float x);

/**
 * @brief Quick-and-dirty @c tanh(x) approximation (4-element quad version).
 * @param[in,out] x Four values `x[0..3]`; overwritten with `qdtanh(x[i])`.
 * @note Absolute error `< 0.0034` (SSE) or `< 0.029` (scalar).
 */
static void qdtanh(float* x);

/**
 * @brief Quick-and-dirty medium-range @c exp(x) approximation (scalar).
 * @param[in] x Input value (recommended range `0 <= x <= 10`).
 * @return Approximate `exp(x)` (relative error `< 1.2e-4` for `0 <= x <= 10`).
 */
static float qdexp(float x);

/**
 * @brief Quick-and-dirty medium-range @c exp(x) approximation (4-element quad version).
 * @param[in,out] x Four values `x[0..3]` (recommended `0 <= x[i] <= 10`); overwritten with `qdexp(x[i])`.
 * @note Relative error `< 1.2e-4` within `0 <= x <= 10`.
 */
static void qdexp(float* x);

/**
 * @brief Fast medium-range @c exp(x) approximation (scalar).
 * @param[in] x Input value (recommended range `0 <= x <= 10`).
 * @return Approximate `exp(x)` (relative error `< 2.3e-6` for `0 <= x <= 10`).
 */
static float fexp(float x);

/**
 * @brief Fast medium-range @c exp(x) approximation (4-element quad version).
 * @param[in,out] x Four values `x[0..3]` (recommended `0 <= x[i] <= 10`); overwritten with `fexp(x[i])`.
 * @note Relative error `< 2.3e-6` within `0 <= x <= 10`.
 */
static void fexp(float* x);

/** @brief Inverse hyperbolic sine (`float`). @param[in] x Input value. @return `asinh(x)`. */
static float asinhf(float x);
/** @brief Inverse hyperbolic sine (`double`). @param[in] x Input value. @return `asinh(x)`. */
static double asinh(double x);

/** @brief Inverse hyperbolic cosine (`float`). @param[in] x Input value (`>= 1`). @return `acosh(x)`. */
static float acoshf(float x);
/** @brief Inverse hyperbolic cosine (`double`). @param[in] x Input value (`>= 1`). @return `acosh(x)`. */
static double acosh(double x);

/** @brief Inverse hyperbolic tangent (`float`). @param[in] x Input value (`|x| < 1`). @return `atanh(x)`. */
static float atanhf(float x);
/** @brief Inverse hyperbolic tangent (`double`). @param[in] x Input value (`|x| < 1`). @return `atanh(x)`. */
static double atanh(double x);

/**
 * @brief Error function (`float`).
 * @param[in] x Input value.
 * @return `erf(x)`.
 * @note Consider erfcf() for tail precision and probit() for the inverse.
 */
static float erff(float x);

/**
 * @brief Error function (`double`).
 * @param[in] x Input value.
 * @return `erf(x)`.
 * @note Consider erfc() for tail precision and probit() for the inverse.
 */
static double erf(double x);

/**
 * @brief Complementary error function (`float`).
 * @param[in] x Input value.
 * @return `erfc(x)`.
 * @note Use `erfcf(-x)` instead of `2 - erfcf(x)` for `x << 0` to avoid cancellation.
 *       If tail resolution is not needed, erff() is roughly twice as fast.
 */
static float erfcf(float x);

/**
 * @brief Complementary error function (`double`).
 * @param[in] x Input value.
 * @return `erfc(x)`.
 * @note Use `erfc(-x)` instead of `2 - erfc(x)` for `x << 0` to avoid cancellation.
 *       If tail resolution is not needed, erf() is roughly twice as fast.
 */
static double erfc(double x);

/**
 * @brief Probit function (inverse CDF of the standard normal distribution).
 * @param[in] x Probability in `[0, 1]`.
 * @return `probit(x) = sqrt(2) * erf^-1(2*x - 1)`.
 */
static float probit(float x);

/**
 * @brief Natural logarithm of the gamma function (`float`).
 * @param[in] x Positive input (`x > 0`).
 * @return `ln(Gamma(x))` (relative + absolute error `< 3e-7`).
 */
static float gammalnf(float x);

/**
 * @brief Natural logarithm of the gamma function (`double`).
 * @param[in] x Positive input (`x > 0`).
 * @return `ln(Gamma(x))`.
 */
static double gammaln(double x);

/**
 * @brief Regularized lower incomplete gamma function `P(x, y)`.
 * @param[in] x Shape parameter (`0 < x < 1e6`).
 * @param[in] y Upper integration limit (`y >= 0`).
 * @return `P(x, y)` on success, or `-1.0f` if arguments are out of range.
 * @note Iterative implementation; can be slow for large @p x very close to @p y.
 */
static float rgamma(float x, float y);

/**
 * @brief Regularized incomplete beta function `I(x, a, b)`.
 * @param[in] x Evaluation point in `[0, 1]`.
 * @param[in] a Shape parameter (`0 < a < 1e6`).
 * @param[in] b Shape parameter (`0 < b < 1e6`).
 * @return `I(x, a, b)` on success, or `-1.0f` if arguments are out of range.
 * @note Iterative implementation; can be slow when @p a or @p b are large and output is near `0.5`.
 */
static float rbeta(float x, float a, float b);

/**
 * @brief Bessel function of the first kind `J_n(x)`.
 * @param[in] x Argument.
 * @param[in] n Order.
 * @return `J_n(x)`.
 */
static float bessj(float x, int n);

/**
 * @brief Fast rounding `double` to `int` conversion.
 * @param[in] x Input value in `[-2^31, 2^31 - 1]`.
 * @return Nearest integer to @p x (independent of FPU/SSE rounding mode).
 */
static int fdtoi(double x);

/**
 * @brief Fast truncating `double` to `int` conversion (toward zero).
 * @param[in] x Input value in `[-2^31, 2^31 - 1]`.
 * @return Integer between `0` and @p x closest to @p x.
 */
static int ffdtoi(double x);

/**
 * @brief Fast truncating split of a non-negative `double` into integer and fractional parts.
 * @param[in,out] x Input value in `[0, 2^31 - 1]`; overwritten with its fractional part in `[0, 1)`.
 * @return Largest integer `<= x`.
 */
static int fsplit(double &x);

/**
 * @brief Finds a root of a scalar function by bisection.
 * @param[in] f      Callback of signature `float myfunc(float x, float* p, int n)` with @p p independent of @c x.
 * @param[in] p      Parameter array `p[0..n-1]` forwarded to @p f.
 * @param[in] n      Number of parameters in @p p.
 * @param[in] xmax   Upper bound of the search interval.
 * @param[in] xmin   Lower bound of the search interval.
 * @param[in] maxerr Maximum absolute root error (`0` for highest precision, `> 0` for faster convergence).
 * @return Root `x` where `f(x, p, n) == 0`.
 * @note @p xmax and @p xmin must yield non-zero function values of opposite sign; bisection guarantees
 *       termination within a fixed upper bound of evaluations.
 */
static float froot(	float (*f)(float,float*,int), float* p, int n,
					float xmax, float xmin, float maxerr=0			);

/** @} */

/** @name Polynomials
 *  Power-series form: `sum(i = 0..d) c[i] * x^i`.
 *  Chebyshev-series form: `sum(i = 0..d) c[i] * T_i(x)` where `T_i` is the i-th Chebyshev polynomial of the first kind.
 *  @{
 */

/**
 * @brief Finds all complex roots of a real polynomial (`float` coefficients).
 * @param[in]  c Real polynomial coefficients `c[0..d]`.
 * @param[out] r Complex roots `r[0..2*d-1]` interleaved as `{re0, im0, ..., re_{d-1}, im_{d-1}}`.
 * @param[in]  d Polynomial degree.
 * @return Number of roots found, or `-1` in pathologic cases.
 * @note Tailored for real-time DSP with guaranteed finite runtime. Prefer the `double*` overload
 *       by default unless speed outweighs precision and roots are well separated.
 */
static int roots(float* c, float* r, int d);

/**
 * @brief Finds all complex roots of a real polynomial (`double` coefficients; recommended default).
 * @param[in]  c Real polynomial coefficients `c[0..d]`.
 * @param[out] r Complex roots `r[0..2*d-1]` interleaved as `{re0, im0, ..., re_{d-1}, im_{d-1}}`.
 * @param[in]  d Polynomial degree.
 * @return Number of roots found, or `-1` in pathologic cases.
 */
static int roots(double* c, float* r, int d);

/**
 * @brief Constructs a monic polynomial from @p d complex roots (`cre[d] = 1`, `cim[d] = 0`).
 * @param[out] cre Real parts of polynomial coefficients `cre[0..d]`.
 * @param[out] cim Imaginary parts of polynomial coefficients `cim[0..d]`.
 * @param[in]  r   Interleaved complex roots `r[0..2*d-1] = {re0, im0, ..., re_{d-1}, im_{d-1}}`.
 * @param[in]  d   Number of roots (polynomial degree).
 */
static void roottops(double* cre, double* cim, float* r, int d);

/**
 * @brief Symbolic polynomial addition `a <- a + b` (`float`).
 * @param[in,out] a  Polynomial coefficients; must hold at least `max(da, db) + 1` elements.
 * @param[in]     da Degree of @p a.
 * @param[in]     b  Polynomial coefficients `b[0..db]`.
 * @param[in]     db Degree of @p b.
 */
static void addpoly(float* a, int da, float* b, int db);

/**
 * @brief Symbolic polynomial addition `a <- a + b` (`double`).
 * @param[in,out] a  Polynomial coefficients; must hold at least `max(da, db) + 1` elements.
 * @param[in]     da Degree of @p a.
 * @param[in]     b  Polynomial coefficients `b[0..db]`.
 * @param[in]     db Degree of @p b.
 */
static void addpoly(double* a, int da, double* b, int db);

/**
 * @brief Symbolic polynomial subtraction `a <- a - b` (`float`).
 * @param[in,out] a  Polynomial coefficients; must hold at least `max(da, db) + 1` elements.
 * @param[in]     da Degree of @p a.
 * @param[in]     b  Polynomial coefficients `b[0..db]`.
 * @param[in]     db Degree of @p b.
 */
static void subpoly(float* a, int da, float* b, int db);

/**
 * @brief Symbolic polynomial subtraction `a <- a - b` (`double`).
 * @param[in,out] a  Polynomial coefficients; must hold at least `max(da, db) + 1` elements.
 * @param[in]     da Degree of @p a.
 * @param[in]     b  Polynomial coefficients `b[0..db]`.
 * @param[in]     db Degree of @p b.
 */
static void subpoly(double* a, int da, double* b, int db);

/**
 * @brief Symbolic polynomial multiplication by a scalar `c <- a * c` (`float`).
 * @param[in,out] c Polynomial coefficients `c[0..d]`.
 * @param[in]     a Scalar multiplier.
 * @param[in]     d Polynomial degree.
 */
static void mulpoly(float* c, float a, int d);

/**
 * @brief Symbolic polynomial multiplication by a scalar `c <- a * c` (`double`).
 * @param[in,out] c Polynomial coefficients `c[0..d]`.
 * @param[in]     a Scalar multiplier.
 * @param[in]     d Polynomial degree.
 */
static void mulpoly(double* c, double a, int d);

/**
 * @brief Symbolic polynomial multiplication `a <- a * b` (`float`).
 * @param[in,out] a  Input `a[0..da]`; overwritten with product `a[0..da+db]`.
 * @param[in]     da Degree of @p a.
 * @param[in]     b  Polynomial `b[0..db]`.
 * @param[in]     db Degree of @p b.
 * @note Ensure @p a has space for `da + db + 1` elements.
 */
static void pmulpoly(float* a, int da, float* b, int db);

/**
 * @brief Symbolic polynomial multiplication `a <- a * b` (`double`).
 * @param[in,out] a  Input `a[0..da]`; overwritten with product `a[0..da+db]`.
 * @param[in]     da Degree of @p a.
 * @param[in]     b  Polynomial `b[0..db]`.
 * @param[in]     db Degree of @p b.
 * @note Ensure @p a has space for `da + db + 1` elements.
 */
static void pmulpoly(double* a, int da, double* b, int db);

/**
 * @brief Symbolic argument scaling `c[i] <- a^i * c[i]` (`float`).
 * @param[in,out] c Polynomial coefficients `c[0..d]`.
 * @param[in]     a Scaling constant.
 * @param[in]     d Polynomial degree.
 */
static void scalepoly(float* c, float a, int d);

/**
 * @brief Symbolic argument scaling `c[i] <- a^i * c[i]` (`double`).
 * @param[in,out] c Polynomial coefficients `c[0..d]`.
 * @param[in]     a Scaling constant.
 * @param[in]     d Polynomial degree.
 */
static void scalepoly(double* c, double a, int d);

/**
 * @brief Symbolic polynomial composition `a(x) <- a(b(x))` (`float`).
 * @param[in,out] a  Input `a[0..da]`; overwritten with `a[0..da*db]`.
 * @param[in]     da Degree of @p a.
 * @param[in]     b  Substitution polynomial `b[0..db]`.
 * @param[in]     db Degree of @p b.
 * @note Ensure @p a has space for `da * db + 1` elements.
 */
static void sspoly(float* a, int da, float* b, int db);

/**
 * @brief Symbolic polynomial composition `a(x) <- a(b(x))` (`double`).
 * @param[in,out] a  Input `a[0..da]`; overwritten with `a[0..da*db]`.
 * @param[in]     da Degree of @p a.
 * @param[in]     b  Substitution polynomial `b[0..db]`.
 * @param[in]     db Degree of @p b.
 * @note Ensure @p a has space for `da * db + 1` elements.
 */
static void sspoly(double* a, int da, double* b, int db);

/** @brief Reverses coefficient order of polynomial `c[0..d]` (`float`). @param[in,out] c Coefficients `c[0..d]`. @param[in] d Degree. */
static void revpoly(float* c, int d);
/** @brief Reverses coefficient order of polynomial `c[0..d]` (`double`). @param[in,out] c Coefficients `c[0..d]`. @param[in] d Degree. */
static void revpoly(double* c, int d);

/**
 * @brief Symbolic polynomial differentiation (`float`); sets `c[d] = 0`.
 * @param[in,out] c Polynomial coefficients `c[0..d]`.
 * @param[in]     d Degree of the input polynomial.
 */
static void diffpoly(float* c, int d);

/**
 * @brief Symbolic polynomial differentiation (`double`); sets `c[d] = 0`.
 * @param[in,out] c Polynomial coefficients `c[0..d]`.
 * @param[in]     d Degree of the input polynomial.
 */
static void diffpoly(double* c, int d);

/**
 * @brief Symbolic polynomial integration `c[0..d-1] -> c[0..d]` (`float`).
 * @param[in,out] c Input coefficients `c[0..d-1]`; overwritten with integrated polynomial `c[0..d]`.
 * @param[in]     d Degree of the *output* polynomial.
 */
static void integratepoly(float* c, int d);

/**
 * @brief Symbolic polynomial integration `c[0..d-1] -> c[0..d]` (`double`).
 * @param[in,out] c Input coefficients `c[0..d-1]`; overwritten with integrated polynomial `c[0..d]`.
 * @param[in]     d Degree of the *output* polynomial.
 */
static void integratepoly(double* c, int d);

/**
 * @brief Computes power-series coefficients of the @p d-th degree Chebyshev polynomial of the first kind `T_d(x)`.
 * @param[out] c Coefficients `c[0..d]`.
 * @param[in]  d Polynomial degree.
 */
static void chebypoly(double* c, int d);

/**
 * @brief Converts a @p d-th degree Chebyshev series to power-series coefficients in place.
 * @param[in,out] c Chebyshev coefficients `c[0..d]`; overwritten with power-series coefficients.
 * @param[in]     d Series degree.
 */
static void chebytops(double* c, int d);

/**
 * @brief Converts a @p d-th degree power series to Chebyshev-series coefficients in place.
 * @param[in,out] c Power-series coefficients `c[0..d]`; overwritten with Chebyshev coefficients.
 * @param[in]     d Series degree.
 */
static void pstocheby(double* c, int d);

/** @} */

/** @name Interpolation
 *  @{
 */

/**
 * @brief Linear interpolation of `y(x)` for `x` in `[0, 1]`.
 * @param[in] y Endpoint values `y[0..1] = {y(0), y(1)}`.
 * @param[in] x Interpolation position in `[0, 1]`.
 * @return Linearly interpolated value `y(x)`.
 * @note Use fsplit() to split a fractional index into base index and @p x.
 */
static float fitlin(float* y, float x);

/**
 * @brief Fits a parabola through `(-1, ym1)`, `(0, y0)`, `(1, y1)` and returns its extremum.
 * @param[in] ym1 Value `y(-1)`.
 * @param[in] y0  Value `y(0)`.
 * @param[in] y1  Value `y(1)`.
 * @return `cpx` `{x_ext, y_ext}`, or `{0, y0}` if no extremum lies in `[-1, 1]`.
 */
static cpx paraext(float ym1, float y0, float y1);	

/**
 * @brief Fits a cubic polynomial `c[0] + c[1]*x + c[2]*x^2 + c[3]*x^3` through two points with explicit gradients.
 * @param[out] c  Cubic coefficients `c[0..3]`.
 * @param[in]  x0 Abscissa of point 1.
 * @param[in]  y0 Ordinate of point 1.
 * @param[in]  m0 Gradient at point 1.
 * @param[in]  x1 Abscissa of point 2.
 * @param[in]  y1 Ordinate of point 2.
 * @param[in]  m1 Gradient at point 2.
 * @note Best accuracy is obtained in `[x0, x1]`.
 */
static void fitcubic(double* c, float x0, float y0, float m0, 
						float x1, float y1, float m1);

/**
 * @brief Fits a cubic polynomial through `(x[1], y[1])` and `(x[2], y[2])` with continuous gradients from 4 arbitrary points.
 * @param[out] c Cubic coefficients `c[0..3]`.
 * @param[in]  x Four abscissas `x[0..3] = {xm1, x0, x1, x2}`.
 * @param[in]  y Four ordinates `y[0..3] = {ym1, y0, y1, y2}`.
 * @note Best accuracy is obtained in `[x[1], x[2]]`.
 */
static void fitcubic(double* c, float* x, float* y);

/**
 * @brief Fast cubic fit for unit-spaced abscissas `x = {-1, 0, 1, 2}` (`float` coefficients).
 * @param[out] c Cubic coefficients `c[0..3]`.
 * @param[in]  y Four ordinates `y[0..3] = {y(-1), y(0), y(1), y(2)}`.
 * @note Best accuracy is obtained in `[0, 1]`.
 */
static void fitcubic(float* c, float* y);

/**
 * @brief Fast cubic interpolation at `x` in `[0, 1]` for unit-spaced abscissas `{-1, 0, 1, 2}`.
 * @param[in] y Four ordinates `y[0..3] = {y(-1), y(0), y(1), y(2)}`.
 * @param[in] x Evaluation point in `[0, 1]`.
 * @return Interpolated value `y(x)`.
 * @note Use fsplit() to split a fractional index into base index and @p x.
 */
static float fitcubic(float* y, float x);

/**
 * @brief Computes a @p d-th degree Chebyshev approximation of uniformly tabulated `y(x)` on `[-1, 1]`.
 *
 * Approximates `y(x) ~ sum(i = 0..d) c[i] * T_i(x)`.
 *
 * @param[out] c    Chebyshev coefficients `c[0..d]`.
 * @param[in]  d    Approximation degree.
 * @param[in]  y    Tabulated values `y[0..size-1]` uniformly spaced over `x = -1..1`.
 * @param[in]  size Number of tabulated points.
 * @return Approximation error relative to `max |y|`.
 * @note Use BlkDsp::maplin() for arbitrary x-ranges, BlkDsp::polyfit() for noisy/irregular data,
 *       and chebytops() to convert the Chebyshev series to a power-series polynomial.
 */
static float chebyapprox(double* c, int d, float* y, int size);

/** @} */

/** @name Differential Equations
 *  @{
 */

/**
 * @brief Computes one step `deltay` using the classic 4th-order Runge-Kutta (RK4) method.
 *
 * Approximates `y(x + deltax) = y(x) + deltay` for `dy/dx = func(y(x), p[0..n-1])` with @p p independent of `x`.
 *
 * Usage:
 * 1. Define `float myfunc(float y, float* p, int n)`.
 * 2. Initialize `y`.
 * 3. Repeatedly execute `y += SpecMath::rk4(myfunc, p, n, y, deltax)`.
 *
 * @param[in] f      Derivative callback `float myfunc(float y, float* p, int n)`.
 * @param[in] p      Parameter array `p[0..n-1]` passed to @p f.
 * @param[in] n      Number of parameters in @p p.
 * @param[in] y      Current state value `y(x)`.
 * @param[in] deltax Integration step size.
 * @return State increment `deltay`.
 * @note For coupled ODE systems: call rk4() for each variable (passing the other variables in @p p)
 *       and save each `deltay` before updating all variables simultaneously. For time-dependent
 *       systems, add a state variable `t` with `dt/dx = 1.0f`.
 */
static float rk4(	float (*f)(float,float*,int), float* p, int n,
					float y, float deltax							);

/** @} */

/** @name Filter Design
 *  General-purpose discrete-time 2nd-order filters are obtained by designing a continuous-time
 *  filter (dsbilin(), dsbiquad()) and transforming it via stoz(). Design filters of order > 2
 *  as a cascade of 1st- and 2nd-order sections using fqbutter(), fqbessel(), or fqcheby()
 *  followed by fqlowpass(), fqhighpass(), or fqbandpass().
 *  @{
 */

/**
 * @brief Designs a discrete-time 1st-order filter `H(z) = (b[0] + b[1]*z^-1) / (1 + a[1]*z^-1)`.
 * @param[out] a      Denominator coefficients `a[0..1]` (`a[0] = 1`).
 * @param[out] b      Numerator coefficients `b[0..1]`.
 * @param[in]  fc     -3 dB corner or shelving midpoint frequency as a fraction of the sample rate.
 * @param[in]  type   Filter type: `0` lowpass, `2` highpass, `4` low shelf, `5` high shelf, `7` allpass.
 * @param[in]  dbgain Shelving gain in dB (default: `0`).
 */
static void dzbilin(float* a, float* b, float fc, int type, float dbgain=0);

/**
 * @brief Designs a discrete-time audio EQ biquad `H(z) = (b[0] + b[1]*z^-1 + b[2]*z^-2) / (1 + a[1]*z^-1 + a[2]*z^-2)`.
 *
 * Based on the Audio EQ Cookbook formulae by Robert Bristow-Johnson.
 *
 * @param[out] a      Denominator coefficients `a[0..2]` (`a[0] = 1`).
 * @param[out] b      Numerator coefficients `b[0..2]`.
 * @param[in]  fc     -3 dB corner / center / shelving midpoint frequency as a fraction of the sample rate.
 * @param[in]  qbw    Quality factor if `> 0`, or `-bandwidth` in octaves if `<= 0`.
 * @param[in]  type   Filter type: `0` lowpass, `1` bandpass, `2` highpass, `3` notch,
 *                    `4` low shelf, `5` high shelf, `6` peaking, `7` allpass.
 * @param[in]  dbgain Peaking / shelving gain in dB (default: `0`).
 */
static void eqzbiquad(double* a, double* b, float fc, float qbw, int type,
						float dbgain=0);

/**
 * @brief Converts a continuous-time transfer function to discrete time via the bilinear z-transform.
 *
 * Transforms `G(s) = (d[0] + ... + d[order]*s^order) / (c[0] + ... + c[order]*s^order)`
 * into `H(z) = (b[0] + ... + b[order]*z^-order) / (1 + a[1]*z^-1 + ... + a[order]*z^-order)`.
 *
 * @param[out] a     Discrete-time denominator coefficients `a[0..order]` (`a[0] = 1`).
 * @param[out] b     Discrete-time numerator coefficients `b[0..order]`.
 * @param[in]  c     Continuous-time denominator coefficients `c[0..order]`.
 * @param[in]  d     Continuous-time numerator coefficients `d[0..order]`.
 * @param[in]  order Transfer-function order.
 * @param[in]  fs    Sample rate in Hz.
 */
static void stoz(double* a, double* b, float* c, float* d, int order,
				 float fs);

/**
 * @brief Designs a continuous-time 1st-order filter `G(s) = (b[0] + b[1]*s) / (a[0] + s)`.
 * @param[out] a      Denominator coefficients `a[0..1]` (`a[1] = 1`).
 * @param[out] b      Numerator coefficients `b[0..1]`.
 * @param[in]  fc     -3 dB corner or shelving midpoint frequency in Hz.
 * @param[in]  type   Filter type: `0` lowpass, `2` highpass, `4` low shelf, `5` high shelf, `7` allpass.
 * @param[in]  dbgain Shelving gain in dB (default: `0`).
 */
static void dsbilin(float* a, float* b, float fc, int type, float dbgain=0);

/**
 * @brief Designs a continuous-time 2nd-order filter `G(s) = (b[0] + b[1]*s + b[2]*s^2) / (a[0] + a[1]*s + s^2)`.
 * @param[out] a      Denominator coefficients `a[0..2]` (`a[2] = 1`).
 * @param[out] b      Numerator coefficients `b[0..2]`.
 * @param[in]  fc     -3 dB corner / center / shelving midpoint frequency in Hz.
 * @param[in]  qbw    Quality factor if `> 0`, or `-bandwidth` in octaves if `<= 0`.
 * @param[in]  type   Filter type: `0` lowpass, `1` bandpass, `2` highpass, `3` notch,
 *                    `4` low shelf, `5` high shelf, `6` peaking, `7` allpass.
 * @param[in]  dbgain Peaking / shelving gain in dB (default: `0`).
 */
static void dsbiquad(float* a, float* b, float fc, float qbw, int type,
					 float dbgain=0);

/**
 * @brief Computes normalized (fc = 1 Hz) Butterworth lowpass cascade stage frequencies and Q factors.
 * @param[out] f Corner frequencies `f[0..N-1]`, where `N = d/2` (even @p d) or `(d+1)/2` (odd @p d).
 * @param[out] q Quality factors `q[0..N-1]`.
 * @param[in]  d Filter order.
 * @note All stages are 2nd-order except the final stage of odd-order filters, which is 1st-order with `q = 0`.
 */
static void fqbutter(float* f, float* q, int d);

/**
 * @brief Computes normalized (fc = 1 Hz) Bessel lowpass cascade stage frequencies and Q factors.
 * @param[out] f Corner frequencies `f[0..N-1]`, where `N = d/2` (even @p d) or `(d+1)/2` (odd @p d).
 * @param[out] q Quality factors `q[0..N-1]`.
 * @param[in]  d Filter order (`d <= 10`).
 * @note All stages are 2nd-order except the final stage of odd-order filters, which is 1st-order with `q = 0`.
 */
static void fqbessel(float* f, float* q, int d);

/**
 * @brief Computes normalized (fc = 1 Hz) Chebyshev type 1 lowpass cascade stage frequencies and Q factors.
 * @param[out] f   Corner frequencies `f[0..N-1]`, where `N = d/2` (even @p d) or `(d+1)/2` (odd @p d).
 * @param[out] q   Quality factors `q[0..N-1]`.
 * @param[in]  rdb Passband ripple in dB.
 * @param[in]  d   Filter order.
 * @note All stages are 2nd-order except the final stage of odd-order filters, which is 1st-order with `q = 0`.
 */
static void fqcheby(float* f, float* q, float rdb, int d);

/**
 * @brief Scales @p n normalized lowpass stage frequencies to corner frequency @p fc.
 * @param[in,out] f  Stage corner frequencies `f[0..n-1]`.
 * @param[in]     fc Target corner frequency in Hz.
 * @param[in]     n  Number of stages.
 * @param[in]     fs Optional sample rate in Hz (`> 0` pre-warps frequencies for stoz(); default: `0`).
 */
static void fqlowpass(float* f, float fc, int n, float fs=0);

/**
 * @brief Converts @p n normalized lowpass stage frequencies to a highpass with corner frequency @p fc.
 * @param[in,out] f  Stage corner frequencies `f[0..n-1]`.
 * @param[in]     fc Target corner frequency in Hz.
 * @param[in]     n  Number of stages.
 * @param[in]     fs Optional sample rate in Hz (`> 0` pre-warps frequencies for stoz(); default: `0`).
 */
static void fqhighpass(float* f, float fc, int n, float fs=0);

/**
 * @brief Converts @p n normalized lowpass stages into up to `2 * n` 2nd-order bandpass stages.
 * @param[in,out] f  Input normalized lowpass frequencies `f[0..n-1]`; overwritten with bandpass center
 *                   frequencies `f[0..2*n-1]` (`0` indicates no filter at that slot).
 * @param[in,out] q  Input quality factors `q[0..n-1]` (`q < 0.5` yields a single 2nd-order stage);
 *                   overwritten with bandpass Q factors `q[0..2*n-1]`.
 * @param[out]    g  Associated bandpass gain factors `g[0..2*n-1]`.
 * @param[in]     fc Bandpass center frequency in Hz.
 * @param[in]     bw Absolute bandwidth in Hz.
 * @param[in]     n  Number of input lowpass stages.
 * @param[in]     fs Optional sample rate in Hz (`> 0` pre-warps frequencies for stoz(); default: `0`).
 * @note Check `f[i] != 0` to determine whether slot `i` contains an active bandpass stage.
 */
static void fqbandpass(float* f, float* q, float* g, float fc, float bw,
						int n, float fs=0);

/** @} */

//----------------------------- internal only ------------------------------------
private:
static int findroot(float* k, float* r, int d);
static int findroot(double* k, double* r, int d);
static double dbesj0(double x);
static double dbesj1(double x);
};

}	// end library specific namespace

#include "SpecMathInline.h"			// inline methods

#endif

