# Changelog

All notable changes to the **ICST DSP Library (`icst-dsplib`)** are documented in this file.

## `v1.3.2` (2026, Stefano Papetti)

### Fixed
- **`Neuro` (`PCA`, `Neurons`, `Axons`, `Kohonen`)**:
  - `PCA::ica`: guarded invalid/zero dimensions (`vsize <= 0 || m <= 0 || n <= 0`) and `sseallocf` NULL returns; pre-orthogonalized initial weights with deterministic basis-vector recovery; added a hard iteration cap (`maxiter = 200`) with sign-aligned oscillation damping so pure Gaussian noise and mixed live audio never hang in limit cycles; clamped `v` to `[-100, 100]` before `SpecMath::qdtanh` to prevent SSE2 `NaN` cascades; guarded Gram-Schmidt / fixed-point zero-collapse; and recomputed final `ics` from the final orthonormal weights on every exit.
  - `PCA::pcomp`: guarded `vsize <= 0 || vecs <= 0 || n <= 0` and `sseallocf` NULL returns; normalized initial random `pcs` to prevent premature 2-iteration exits; added a safety iteration cap (`maxiter = 500`); and added a relative-energy deflation floor (`100 * FLT_EPSILON^2`) so rank-deficient/duplicate/DC channels stop cleanly instead of amplifying rounding noise.
  - `Neurons`: zero-initialized `n[1..k]` in the constructor after setting bias `n[0] = 1.0f`.
  - `Axons`: initialized `weff = NULL; blon = false;` at constructor entry and guarded `w == NULL` / `pin == NULL` / `pon == NULL` before dereferencing layer pointers across all methods.
  - `Kohonen`: initialized `cnt = NULL;` in the constructor, guarded cascading OOM allocations, and guarded `vecs <= 0` in `KMeans`.

### Added
- Expanded `tests/test_core.cpp` with `test_neuro_edge_and_ica()` covering `PCA::ica` live-audio separation accuracy, 40-trial Gaussian noise and 20-trial mixed live-audio stress tests, zero-collapse / rank-deficient / degenerate dimension tests, 16-D `PCA::pcomp` accuracy & rank-2 detection, and `Neurons`/`Axons`/`Kohonen` safety guards.

---

## `v1.3.1` (2026, Stefano Papetti)

### Added
- Real-time-safe overloads and `*_worksize()` helpers for all allocating `AudioAnalysis` routines (`fundamental`, `lpanalyze`, gliding `lplsynth`, `lpctolsf`, static & gliding `lpssynth`, `mqtracks`, `spectomfcc`, `matchingpursuit`) with zero audio-thread heap allocations.
- Refcounted copy constructors (and defaulted copy assignment) under `CriticalSection` for `SampleOsc`, `ChambFilter`, and `MoogFilter`.
- `TODO.md` tracking deferred offline/adversarial audit items and future roadmap.
- Expanded `tests/test_core.cpp` with equivalence checks for all new RT-safe `AudioAnalysis` overloads, degenerate-input coverage (all-zero buffers, DC-only signals, minimal sizes/orders), and Wave 1 & Wave 2 regression tests (including cross-platform temp directory handling).

### Fixed
- **`AudioSynth`**:
  - `WaveOsc`, `Envelope`, `FMOsc`, `VAOsc`, `RawSawOsc`: fixed SPSC `std::atomic` payload/counter ordering, replaced spin loops with single-check counter updates, and cast to `unsigned int` before `<< 2` in `SetPhase` to eliminate shift UB.
  - `Envelope`: initialized `a = b = c = x = dx = 0.0f` in constructor, guarded `values <= 0` in `Update`, clamped `maxsegs >= 4` for `ENVELOPE_P_ABDSR`, and fixed `SetSegment` type-5 check from `fabs(x)` to `fabsf(startlevel)`.
  - `WaveOsc`: guarded `samples <= 0`, computed `dwave` with `double` `1.0 / samples`, clamped `w`/`wi` strictly within bounds, and guarded `pconv > FLT_MIN` when `maxpitch == minpitch`.
  - `VarDelay`: guarded `samples <= 0`, computed `dinc` with `double` `1.0 / samples`, and clamped `delay >= 0`.
  - `RawSawOsc`: lowered LFO mode threshold from `0.0038 * smprate` to `0.0019 * smprate` to prevent signed `int32` overflow.
  - `ChambFilter`: removed extra `b += (f * a);` pre-loop update in mode `0` (LP) on `Update` and `UpdateCmp`, restoring block-size invariance while preserving lowpass response.
- **`AudioAnalysis`**:
  - `fundamental`: fixed heap buffer over-read (`type = 0..2`) and division-by-zero (`type = 3`, YIN) on silent, DC-only, and tiny buffers, added YIN non-periodic impulse `{0, 0}` return, and guarded all 5 parabolic peak/dip denominators.
  - `spec`: zeroed `amp[i + 1] = 0.0f` on peak bins in both branches and guarded log-parabolic denominator `denom > FLT_MIN`.
  - `prespec`: guarded `size <= 0`, `fabsf(sum) > FLT_MIN`, `size < 16`, and zero-denominator `u[i]` / `c[0]` to prevent `NaN` in `aic`.
  - `nlms`: kept anti-denormal epsilon in the denominator (`__max(rms, 0.0) + eps`) instead of seeding `rms` once before the loop.
  - `mqtracks`: clamped `tracks` and set `c[tracks] = -1.0f`, fixed `trklink[k] = i`, and zeroed `tamp[j] = 0` when emitting newly born tracks to prevent duplicates on crossings.
  - `lpssynth` (gliding): aligned `size < 2` continuation state layout (`c[2 * order]` feedback) with `size >= 2`, removed unused `cl`, and updated `lpssynth_worksize` to `4 * order`.
  - `envelope`: guarded `size <= 0` and aligned SSE2 `if (type != 0 && type != 1)` with the scalar path.
  - `costas`: replaced `static unsigned int z` anti-denormal RNG with `thread_local`.
  - Removed orphan unimplemented `oldenvelope` declaration from `src/AudioAnalysis.h`.
- **`BlkDsp` and `CircBuffer`**:
  - `BlkDsp::delay`: wrapped `y == n` to `0` before updating `cp`.
  - `CircBuffer`: added `n < 0`, `n == 0`, `bsize <= 1`, and `n > GetWriteSize()/GetReadSize()` guards in `Write`/`Read`/`GetWriteSize`/`GetReadSize`, fixed sentinel off-by-one (`rptr <= nwptr`), and added full wraparound + bounds checks in `ReadPassive`.
  - `BlkDsp::med3`: guarded `size <= 0` and wrapped `d[1]` access in `if (size > 1)`.
  - `BlkDsp::biquad`: added `if (size <= 0) return;` guard.
  - `BlkDsp::iir1`, `viir1`, `biquad`: replaced `static unsigned int` anti-denormal RNG with `thread_local`.
  - `BlkDsp::realtocpx` & `select`: guarded all optional `NULL` pointer combinations.
- **`SpecMath`**:
  - `roots(double*, float*, int)`: preserved returned root count `n`, copied only `2 * n` values when `n > 0`, and guarded `d <= 0` in both `roots` overloads.
  - `chebyapprox`: handled `size <= 0`, `d < 0`, and `size == 1`, guarded `y[j + 1]` at upper bound, and returned `0.0f` when `maxi == 0`.
  - `fqbessel`, `fqbutter`, `fqcheby`: guarded `if (d <= 0) return;`.
  - `dzbilin` (`type == 5`, highshelf): fixed mirrored midpoint frequency (`tanf(fn) * x`).
  - `fqbandpass`: used local `float bwi = bw * f[i];` per stage (including `fc / bwi` for 1st-order stages) instead of mutating `bw`.
  - `eqzbiquad`: guarded `if (fabs(sn) > DBL_MIN)` so `fc == 0.0f` does not produce `NaN`.
  - `froot`: used `fabsf(xhi - xm)` and `fabsf(xm - xlo)` so decreasing functions iterate properly.
  - `findroot` (`float*` and `double*`): fixed Cauchy bound (`b` instead of `tre`) and perturbed whichever of `xre`/`xim` has larger magnitude for pure-imaginary roots.
  - `bessj`: used `fabs(xd) > static_cast<double>(n)` for negative `x`.
- **`AudioFile`**:
  - Implemented missing `AudioFile::GetSpkPos()`.
  - Added `filename == NULL || filename[0] == 0` guards in `Load`, `LoadRaw`, `SaveWave`, and `AppendWave`.
  - Added `fread` checks across `GotoChunk`, `Load`, `LoadWave`, `LoadAiff`, `AppendWave`, and `ReadExtFloat`, and used 64-bit seeking (`_fseeki64` / `fseeko`).
  - Fixed `LoadRaw` frame `offset` seek (`offset * nchannels * bytesperword`), `ftell(file) < 0` check, and 24-bit `audio` allocation (`psize * nchannels`).
  - Fixed `ReadExtFloat` unsigned wrap via `ldexp` and validated `LoadAiff` sample rates before casting to `unsigned int`.
  - Fixed `Create(0, ...)` / `GetSafePt` SPSC locking race (only set `safe = true` when `size > 0 && audio != NULL`, acquire `locked` and check `safe` before `channel`).
  - Eliminated signed 8-bit and 24-bit/BE shift UB via `signed char` and `uint32_t` / `unsigned short` byte assembly and swaps.

### Documentation & Legal
- Cleaned up the legacy `version 1.2` string in `src/fftooura.h` and added a third-party Ooura FFT notice to `LICENSE`.
- Updated `README.md` with library scope & positioning, and moved detailed release notes into `CHANGELOG.md`.

---

## `v1.3.0` (2026, Stefano Papetti)

### Added
- Real-time-safe `BlkDsp::fir()` overloads accepting a caller-supplied scratch buffer (`float* work`) to avoid audio-thread heap allocations.
- Complete Doxygen API docstrings across all public headers (`src/*.h`), `docs/overview.md`, and automated GitHub Pages deployment with dynamic version injection.
- Expanded the CTest suite (`tests/test_core.cpp`) to cover all core DSP, synthesis, analysis, audio I/O, and neural network classes.

### Fixed
- Replaced legacy `volatile` single-producer/single-consumer thread synchronization in `AudioFile` and `AudioSynth` with C++11 `std::atomic` for ARM64 / weak memory-ordering safety (requiring C++11).
- Fixed wrap-around pointer offset bugs in `CircBuffer::Write/Read/ReadPassive`, an uninitialized heap read in `SpecMath::chebypoly`, and signed integer overflow / shift UB in `WaveOsc`, `FMOsc`, `RawSawOsc`, and `AudioToPM`.

### Changed
- Prepared CMake for downstream embedding (`POSITION_INDEPENDENT_CODE ON`, top-level-only defaults for tests/examples).
- Removed the legacy HTML manual, class diagram PNG, and `examples/max-pd-flext/` (preserved in Git history under `v1.2.2`).

---

## `v1.2.2` (2026, Stefano Papetti)

### Added
- CMake build system (`CMakeLists.txt`) supporting static and shared library builds, automatic SSE2 detection (`ICSTDSP_USE_SSE2`), basic example, and CTest integration.
- Dependency-free CTest core unit test suite (`tests/test_core.cpp`) and GitHub Actions CI across Linux (including ASan/UBSan), macOS, and Windows.

### Fixed
- Cross-platform portability issues: `#include "Common.h"` case sensitivity across `src/*.cpp`, missing `#include <cstdint>` in `src/Common.h`, `const char*` filename parameters in `AudioFile`, and unused parameters in `examples/basic/main.cpp`.
- Signed integer overflow UB in `VAOsc::Update` phase wrap-around (`src/AudioSynth.cpp`).

---

## `v1.2.1` (formerly `v1.2a`) (2012–2017, Stefano Papetti)

### Added
- Class diagram (`doc/ICST_DSP_ClassDiagram.png`) and usage examples (`examples/`).

### Fixed
- `AudioAnalysis::fundamental` condition (`type != 3` → `type < 3`) in `src/AudioAnalysis.cpp`.
- Missing `#include <cstring>` for `memmove`/`memcpy` in `src/BlkDsp.cpp`.

### Documentation
- Clarified comments for all-pole IIR and auto-evolving time-varying 1st-order filters (`src/AudioAnalysis.cpp`, `src/BlkDsp.h`, `src/BlkDsp.cpp`) and MFC build notes (`src/Common.h`).

---

## `v1.2.0` (2010, Beat Frei)

- Original public release (`ICST_DSP_Library_WinMac_V1.2.zip`), including core source files and HTML reference manual.
