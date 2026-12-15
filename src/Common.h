/**
 * @file Common.h
 * @brief Standard includes, platform macros, and shared data types for the ICST DSP Library.
 *
 * Always include this header before any other ICST DSP Library header (and before
 * Windows, Max SDK, or flext headers on Windows). May also be used as a precompiled header.
 *
 * This code is part of the ICST DSP Library. It is released under the
 * 2-clause BSD license.
 * Copyright (c) 2008-2010, Zurich University of the Arts, Beat Frei.
 * Copyright (c) 2011-2026, Zurich University of the Arts, Stefano Papetti.
 * All rights reserved.
 */

#ifndef _ICST_DSPLIB_COMMON_INCLUDED
#define _ICST_DSPLIB_COMMON_INCLUDED

// for testing purposes only
//#define ICSTLIB_NO_SSEOPT
//#define ICSTLIB_DEF_ROUND
//#define ICSTLIB_ENABLE_MFC //requires Multi-Byte character set in VS //stepap
//#define ICSTLIB_USE_IPP

// universal includes that must be provided to the outside
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#ifndef ICSTLIB_NO_SSEOPT 	
	#include <emmintrin.h>	// SSE2 intrinsics
#endif
#ifdef _WIN32
	#ifndef NOMINMAX		// no max/min macros are defined when
		#define NOMINMAX	// "windows.h" is included
	#endif
	#ifdef ICSTLIB_ENABLE_MFC
		#include <afxwin.h>	// MFC core and standard components
	#endif
#endif

/**
 * @def ICSTDSP_SSEALIGN
 * @brief Declares 16-byte alignment for SSE2-optimized arrays (empty when @c ICSTLIB_NO_SSEOPT is defined).
 */
#ifdef ICSTLIB_NO_SSEOPT
	#define ICSTDSP_SSEALIGN
#else
	#if defined(_MSC_VER)
		#define ICSTDSP_SSEALIGN __declspec(align(16))
	#else
		#define ICSTDSP_SSEALIGN __attribute__((aligned(16)))
	#endif
#endif

/** @brief Root namespace for all ICST DSP Library classes, types, and constants. */
namespace icstdsp {		// begin library specific namespace

/** @brief Single-precision complex number. */
class cpx {
public:
	float re; ///< Real part.
	float im; ///< Imaginary part.
};

/** @typedef icstdsp_int64
 *  @brief Portable 64-bit signed integer type.
 */
#if (defined(_MSC_VER) || defined(__BORLANDC__))		
	typedef __int64 icstdsp_int64;
#else
	typedef int64_t icstdsp_int64;
#endif

}	// end library specific namespace

#endif

