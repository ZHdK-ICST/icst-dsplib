# Overview {#overview}

This page summarizes the library-wide conventions, build configuration macros, memory alignment and denormal guidelines, and module layout of the **ICST DSP Library** (`namespace icstdsp`).

## Configuration Macros & CMake Integration

With CMake (3.16+, C++11), platform and architecture defaults are configured automatically (`ICSTDSP_USE_SSE2` defaults to `ON` on x86/x86_64 and `OFF` on ARM64 / Apple Silicon). `icst_dsp` (`icst::dsp`) builds with `POSITION_INDEPENDENT_CODE ON` so it can be linked cleanly into shared libraries, audio plugins, and Max/Pd externals, and `ICSTDSP_BUILD_EXAMPLES` / `ICSTDSP_BUILD_TESTS` default to `OFF` when consumed as a subproject via `FetchContent` or `add_subdirectory`.

When integrating headers directly or customizing builds, the following preprocessor macros are supported:

- **`ICSTLIB_NO_SSEOPT`** — Disables x86 SSE2 intrinsics (`<emmintrin.h>`). Mandatory on non-x86 architectures (such as ARM64) or compilers without SSE2 intrinsics support; automatically defined by CMake when `ICSTDSP_USE_SSE2=OFF`.
- **`ICSTLIB_DEF_ROUND`** — Enable when the floating-point rounding mode is guaranteed to remain in the default state (round-to-nearest) on every library call. Speeds up floating-point-to-integer rounding conversions, `SpecMath::fexp()`, and functions that depend on them.
- **`ICSTLIB_ENABLE_MFC`** — Enables the legacy Windows-only MFC `Chart` module (`src/Chart.h`, `src/Chart.cpp`), which requires MSVC with the Multi-Byte Character Set.
- **`ICSTLIB_USE_IPP`** — Enables Intel Integrated Performance Primitives (IPP) acceleration for selected transforms. Initialize the IPP dispatcher (`ippInit` / `ippStaticInit`), call `BlkDsp::PrepareTransforms()` during startup, and call `BlkDsp::UnPrepareTransforms()` before exit. Note that IPP is external and not BSD-licensed.

### Header Side Effects

Always include `Common.h` before other library headers (and before Windows or host SDK headers on Windows). Including `Common.h`:
- Defines the `icstdsp` namespace, `icstdsp::cpx`, `icstdsp::icstdsp_int64`, and the `ICSTDSP_SSEALIGN` macro.
- Defines `NOMINMAX` on `_WIN32` if not already defined.
- Includes `<cfloat>`, `<cmath>`, `<cstdint>`, `<cstdio>`, `<cstdlib>`, `<emmintrin.h>` (unless `ICSTLIB_NO_SSEOPT` is defined), and `<afxwin.h>` (on `_WIN32` when `ICSTLIB_ENABLE_MFC` is defined).

## General Conventions & Data Layouts

- **Sizes:** `size` always denotes the number of elements to process and must be at least `1` unless documented otherwise.
- **Recommended numeric range:** Keep the vast majority of non-zero `float` values within `1e-18 .. 1e18` (ideally `-1.0f .. 1.0f` for audio). Larger values risk overflow; smaller non-zero values risk denormals.
- **Time series:** Represented as 1D arrays with the last element being the most recent sample.
- **Vectors:** Column or row vectors are 1D arrays starting with the top or leftmost element.
- **Matrices:** An `m x n` matrix is stored in row-major order in a 1D array of length `m * n`:
  `a[m*n] = {a11, ..., a1n, a21, ..., a2n, ..., am1, ..., amn}`.
- **Complex numbers:** Single complex values use `icstdsp::cpx` (defined in `Common.h`, with members `re` and `im`). Complex data series of length `size` are interleaved in a `float` array of length `2 * size`:
  `d[2*size] = {re0, im0, re1, im1, ..., re_{size-1}, im_{size-1}}`.
- **Polynomials:** Unless noted otherwise, polynomials have the form `sum(i = 0..d) c[i] * x^i` with real `float` or `double` coefficients `c[0..d]`.
- **Continuation data:** Parameters labeled *continuation data* preserve filter/delay state across consecutive streaming blocks. Initialize them (typically to `0`) before the first block and leave them unmodified between subsequent calls.
- **Input-only arrays:** Input-only parameters are never modified by a function call.
- **Static vs. stateful classes:** Stateless routines (or routines whose only state is caller-supplied continuation data) are grouped as `static` methods on utility classes (`BlkDsp`, `SpecMath`, `AudioAnalysis`, `PCA`). Stateful DSP/ML/IO components are ordinary C++ objects (`CircBuffer`, `AudioFile`, `AudioSynth` classes, `Neurons`, `Axons`, `Kohonen`).
- **Real-time safety:** For audio callbacks, avoid heap-allocating overloads and pass caller-supplied scratch buffers instead:
  - Use the 6-parameter `BlkDsp::fir(..., float* work)` overloads (`work[0..order-1]`) instead of the 5-parameter `BlkDsp::fir()` overloads.
  - Use the real-time-safe `AudioAnalysis` overloads (`fundamental`, `lpanalyze`, `lplsynth` gliding, `lpctolsf`, `lpssynth` static & gliding, `mqtracks`, `spectomfcc`, `matchingpursuit`) sized via their `*_worksize()` helpers.

## Alignment & Denormals

### Memory Alignment (SSE2)
Many SSE2-optimized functions dispatch dynamically between aligned and unaligned inner loops. While unaligned buffers work transparently, 16-byte aligned arrays yield best performance on x86/x86_64. Use `ICSTDSP_SSEALIGN` for static/stack buffers or `BlkDsp::sseallocf()` / `sseallocd()` / `ssealloci()` / `ssefree()` for heap allocations.

### Denormal Handling
IEEE 754 single-precision numbers with `0 < |x| < ~1e-38` are denormal and can severely degrade real-time performance on some CPUs. The library does not alter global CPU floating-point control flags; instead:
- **Safe numbers** are defined as either `0` or values with very low probability (`p < 0.001`) of having `|x| < 1e-18`.
- Input vectors of safe numbers produce negligible denormals across library routines (except rare polynomials with more than two consecutive zero coefficients).
- Functions that could otherwise decay into denormals (such as IIR filters and synthesis blocks) apply internal anti-denormal schemes that keep outputs small but safe.
- Keep calculations near `[-1, 1]` and use `BlkDsp::prune()` if downstream operations might attenuate small anti-denormal outputs into the unsafe range.

## AudioSynth Conventions

- Sample rate `smprate` must be `> 0`.
- Nominal audio and control range is `-1.0f .. 1.0f`; out-of-range control inputs are clipped internally to each parameter's valid range.
- `Update()` methods linearly glide control parameters from their previous values to the new targets across the block for click-free modulation.
- Single-producer/single-consumer synchronization in `AudioFile` and `AudioSynth` (`WaveOsc`, `Envelope`, `FMOsc`, `VAOsc`, `RawSawOsc`) uses C++11 `std::atomic` (safe on ARM64 and other weak memory-ordering architectures); these classes are non-copyable. Arbitrary concurrent multi-writer access still requires external synchronization.

## Module Overview

| Files | Classes / Symbols | Purpose | Internal Dependencies |
| --- | --- | --- | --- |
| `Common.h` | `cpx`, `icstdsp_int64`, `ICSTDSP_SSEALIGN` | Standard includes, platform macros, and shared types | — |
| `BlkDsp.h`, `BlkDsp.cpp` | `BlkDsp`, `CircBuffer` | Block DSP: transforms, windows, vector/matrix ops, filters, statistics, storage | `SpecMath`, `fftooura` |
| `SpecMath.h`, `SpecMathInline.h`, `SpecMath.cpp` | `SpecMath` | Fast approximations, special functions, polynomials, interpolation, ODEs, filter design | — |
| `AudioAnalysis.h`, `AudioAnalysis.cpp` | `AudioAnalysis` | Reassigned spectral analysis, matching pursuit, cepstrum/MFCC, LPC, NLMS, feature extraction, resynthesis | `BlkDsp`, `SpecMath` |
| `AudioSynth.h`, `AudioSynth.cpp` | `WaveOsc`, `RingMod`, `Noise`, `Delay`, `VarDelay`, `SampleOsc`, `Envelope`, `Amp`, `ChambFilter`, `MoogFilter`, `FMOsc`, `VAOsc`, `RawSawOsc`, `AudioToPM`, `Hilbert`, `Lowpass1`, `Highpass1` | Real-time audio synthesis oscillators, envelopes, delays, and filters | `BlkDsp`, `SpecMath`, `CritSect.h` |
| `Neuro.h`, `Neuro.cpp` | `Neurons`, `Axons`, `Kohonen`, `PCA` | Classical/pedagogical feedforward/recurrent neural networks, SOM/VQ/k-means, PCA, FastICA | `BlkDsp`, `SpecMath` |
| `AudioFile.h`, `AudioFile.cpp` | `AudioFile` | WAVE, AIFF/AIFFC, and RAW audio file I/O with thread-safe buffer locking | — |
| `fftooura.h`, `fftoouraf.cpp`, `fftoourad.cpp` | Internal FFT routines | Ooura FFT backend (Takuya Ooura) | — |
| `MathDefs.h`, `CritSect.h` | `CriticalSection`, internal macros | Math constants/macros and platform critical section wrapper | — |
| `Chart.h`, `Chart.cpp` *(Windows/MFC only)* | `Chart` (inherits `CWnd`) | Legacy MFC 2D plotting (excluded from cross-platform builds and Doxygen) | — |
