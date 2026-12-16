# ICST DSP Library (`icst-dsplib`)

[![CI](https://github.com/ZHdK-ICST/icst-dsplib/actions/workflows/ci.yml/badge.svg)](https://github.com/ZHdK-ICST/icst-dsplib/actions/workflows/ci.yml)
[![Docs](https://github.com/ZHdK-ICST/icst-dsplib/actions/workflows/docs.yml/badge.svg)](https://zhdk-icst.github.io/icst-dsplib/)

A permissive (BSD 2-Clause), zero-dependency, compact (~344 KiB static) C++11 DSP library originally developed by **Beat Frei** at the **Institute for Computer Music and Sound Technology (ICST)**, Zurich University of the Arts (ZHdK), with subsequent maintenance and modernization by **Stefano Papetti**.

The library focuses on **real-time parametric audio analysis and resynthesis**—time-frequency reassigned spectra, McAulay–Quatieri sinusoidal tracking and cubic-phase resynthesis, gliding LPC/LSF lattice resynthesis, 4-estimator pitch/tonality tracking, NLMS adaptive filtering, and wideband Hilbert transforms—alongside compact virtual-analog/wavetable synthesis primitives, block-DSP utilities, audio file I/O, and Windows-only 2D visualization (`Chart`).

**API Documentation:** [https://zhdk-icst.github.io/icst-dsplib/](https://zhdk-icst.github.io/icst-dsplib/) (generated from header docstrings and `docs/overview.md` via `docs/Doxyfile`).

## Scope & Positioning

- **Intended use:** Well suited as a self-contained, permissively licensed shared backend for Max, Pure Data, and SuperCollider externals, embedded/real-time audio tools, and DSP teaching.
- **SIMD & FFT scope:** Not positioned as a modern AVX2/NEON general-purpose SIMD or arbitrary-size FFT library. Hand-written intrinsics target x86 SSE2 with scalar/auto-vectorized fallback on ARM64, and the embedded Ooura FFT is scalar power-of-two only.
- **`Neuro` module:** Retained as classical/pedagogical code (feedforward/recurrent MLP, Kohonen SOM/VQ/k-means, PCA, FastICA) rather than a modern deep-learning framework.

## Repository Structure

- `src/` — Core C++ library headers and implementation files (`namespace icstdsp`).
- `docs/` — Doxygen configuration (`docs/Doxyfile`) and library overview (`docs/overview.md`), published to [GitHub Pages](https://zhdk-icst.github.io/icst-dsplib/).
- `examples/basic/` — Minimal standalone C++ example (`main.cpp`).

## Version History

- **`v1.3.1`** (2026, Stefano Papetti):
  - Added real-time-safe overloads and `*_worksize()` helpers for all allocating `AudioAnalysis` routines (`fundamental`, `lpanalyze`, gliding `lplsynth`, `lpctolsf`, static & gliding `lpssynth`, `mqtracks`, `spectomfcc`, `matchingpursuit`) with zero audio-thread heap allocations.
  - Fixed heap buffer over-read (`type = 0..2`) and division-by-zero (`type = 3`, YIN) on silent, DC-only, and tiny buffers in `AudioAnalysis::fundamental`.
  - Expanded `tests/test_core.cpp` with equivalence checks for all new RT-safe `AudioAnalysis` overloads and degenerate-input coverage (all-zero buffers, DC-only signals, minimal sizes/orders).
  - Hardened `AudioSynth` (`WaveOsc`, `Envelope`, `VarDelay`, `RawSawOsc`, `FMOsc`, `VAOsc`, `SampleOsc`, `ChambFilter`, `MoogFilter`): fixed SPSC `std::atomic` payload/counter ordering and `SetPhase` shift UB, `Envelope` member initialization and ABDSR/type-5 bugs, `WaveOsc`/`VarDelay` `double` glide increments and bounds clamping, `RawSawOsc` LFO threshold (`0.0019 * smprate`) to avoid signed overflow, `SampleOsc`/`ChambFilter`/`MoogFilter` refcounted copy constructors, and `ChambFilter` mode-0 LP block-size invariance.
  - Hardened `AudioAnalysis`: fixed `spec` peak-neighbor zeroing and log-parabolic denominator guard, `prespec` small-size/zero-denominator `NaN` guards, `nlms` anti-denormal denominator epsilon, `mqtracks` sentinel/linkage/crossing-duplicate bugs, gliding `lpssynth` `size < 2` continuation layout (`lpssynth_worksize = 4 * order`), `fundamental` YIN non-periodic impulse return and parabolic denominator guards, `envelope` `size <= 0` and SSE2 `type` parity, `thread_local` anti-denormal RNG in `costas`, and removed orphan `oldenvelope` declaration.
  - Hardened `BlkDsp` and `CircBuffer`: fixed `BlkDsp::delay` `cp` wrap-around, `CircBuffer` capacity/bounds/sentinel/wraparound checks (`Write`/`Read`/`ReadPassive`/`GetWriteSize`), `BlkDsp::med3` `size <= 1` out-of-bounds access, `BlkDsp::biquad` `size <= 0` guard, `thread_local` anti-denormal RNG in `iir1`/`viir1`/`biquad`, and optional `NULL` pointer guards in `realtocpx` and `select`.
  - Hardened `SpecMath`: fixed `roots(double*, ...)` returned count and copy bounds, `chebyapprox` small-size/zero-denominator/upper-bound guards, `fqbessel`/`fqbutter`/`fqcheby` `d <= 0` guards, `dzbilin` (`type == 5`, highshelf) midpoint frequency, `fqbandpass` stage bandwidth mutation and 1st-order stage scaling, `eqzbiquad` `fc == 0` guard, `froot` decreasing-function convergence, `findroot` Cauchy bound and pure-imaginary perturbation, and `bessj` negative-`x` threshold.
  - Hardened `AudioFile`: implemented missing `GetSpkPos()`, added `NULL` filename guards, added `fread` and 64-bit seek (`_fseeki64`/`fseeko`) checks in `GotoChunk`/loaders/append, fixed `LoadRaw` frame `offset` seek and 24-bit allocation size, fixed `ReadExtFloat` unsigned wrap and sample-rate bounds validation, fixed `Create(0, ...)`/`GetSafePt` SPSC locking race, and eliminated signed 8-bit/24-bit shift UB.
  - Added `TODO.md` tracking deferred offline/adversarial audit items and future roadmap.
  - Cleaned up the legacy `version 1.2` string in `src/fftooura.h` and added a third-party Ooura FFT notice to `LICENSE`.
- **`v1.3.0`** (2026, Stefano Papetti):
  - Added real-time-safe `BlkDsp::fir()` overloads accepting a caller-supplied scratch buffer (`float* work`) to avoid audio-thread heap allocations.
  - Replaced legacy `volatile` single-producer/single-consumer thread synchronization in `AudioFile` and `AudioSynth` with C++11 `std::atomic` for ARM64 / weak memory-ordering safety (requiring C++11).
  - Fixed wrap-around pointer offset bugs in `CircBuffer::Write/Read/ReadPassive`, an uninitialized heap read in `SpecMath::chebypoly`, and signed integer overflow / shift UB in `WaveOsc`, `FMOsc`, `RawSawOsc`, and `AudioToPM`.
  - Expanded the CTest suite (`tests/test_core.cpp`) to cover all core DSP, synthesis, analysis, audio I/O, and neural network classes.
  - Added complete Doxygen API docstrings across all public headers (`src/*.h`), `docs/overview.md`, and automated GitHub Pages deployment with dynamic version injection.
  - Prepared CMake for downstream embedding (`POSITION_INDEPENDENT_CODE ON`, top-level-only defaults for tests/examples) and removed the legacy HTML manual, class diagram PNG, and `examples/max-pd-flext/` (preserved in Git history under `v1.2.2`).
- **`v1.2.2`** (2026, Stefano Papetti):
  - Added CMake build system (`CMakeLists.txt`) supporting static and shared library builds, automatic SSE2 detection (`ICSTDSP_USE_SSE2`), basic example, and CTest integration.
  - Fixed cross-platform portability issues: `#include "Common.h"` case sensitivity across `src/*.cpp`, missing `#include <cstdint>` in `src/Common.h`, `const char*` filename parameters in `AudioFile`, and unused parameters in `examples/basic/main.cpp`.
  - Fixed signed integer overflow UB in `VAOsc::Update` phase wrap-around (`src/AudioSynth.cpp`).
  - Added dependency-free CTest core unit test suite (`tests/test_core.cpp`) and GitHub Actions CI across Linux (including ASan/UBSan), macOS, and Windows.
- **`v1.2.1` (formerly `v1.2a`)** (2012–2017, Stefano Papetti):
  - Fixed `AudioAnalysis::fundamental` condition (`type != 3` → `type < 3`) in `src/AudioAnalysis.cpp`.
  - Added missing `#include <cstring>` for `memmove`/`memcpy` in `src/BlkDsp.cpp`.
  - Clarified comments for all-pole IIR and auto-evolving time-varying 1st-order filters (`src/AudioAnalysis.cpp`, `src/BlkDsp.h`, `src/BlkDsp.cpp`) and MFC build notes (`src/Common.h`).
  - Added class diagram (`doc/ICST_DSP_ClassDiagram.png`) and usage examples (`examples/`).
- **`v1.2.0`** (2010, Beat Frei): Original public release (`ICST_DSP_Library_WinMac_V1.2.zip`), including core source files and HTML reference manual.

## Building with CMake

Requires CMake 3.16+ and a C++ compiler. On non-x86 architectures (such as ARM64 / Apple Silicon), `ICSTDSP_USE_SSE2` defaults to `OFF` and automatically defines `ICSTLIB_NO_SSEOPT`.

Static library (default) + smoke test:

```sh
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
```

Shared library (macOS / Linux):

```sh
cmake -S . -B build -DBUILD_SHARED_LIBS=ON
cmake --build build
ctest --test-dir build --output-on-failure
```

Using `icst::dsp` from another CMake project via `FetchContent` (examples and tests are automatically skipped when consumed as a subproject, and `POSITION_INDEPENDENT_CODE` is enabled for linking into shared plugins/externals):

```cmake
include(FetchContent)
FetchContent_Declare(
    icst-dsplib
    GIT_REPOSITORY https://github.com/ZHdK-ICST/icst-dsplib.git
    GIT_TAG        v1.3.0
    GIT_SHALLOW    TRUE
)
FetchContent_MakeAvailable(icst-dsplib)

target_link_libraries(your_target PRIVATE icst::dsp)
```

Or locally via `add_subdirectory`:

```cmake
add_subdirectory(icst-dsplib)
target_link_libraries(your_target PRIVATE icst::dsp)
```

## Build and Compatibility Notes

- **Non-x86 architectures (e.g., ARM64 / Apple Silicon):** Define `ICSTLIB_NO_SSEOPT` (or uncomment it in `src/Common.h`) to disable x86 SSE2 intrinsics (`<emmintrin.h>`).
- **Windows-only `Chart` module:** `src/Chart.h` and `src/Chart.cpp` provide MFC-based 2D visualization and require `ICSTLIB_ENABLE_MFC` together with the Multi-Byte Character Set on MSVC. Exclude `src/Chart.cpp` from macOS and Linux builds.
- **Static vs. dynamic libraries:** On Windows/MSVC, only static library builds (`.lib`) are supported because explicit DLL symbol exports are not defined. On macOS and Linux, both static and dynamic builds are supported.
- **Windows `min`/`max` macro conflict:** Include `icst-dsplib` headers (`src/Common.h` defines `NOMINMAX`) *before* Windows, Max SDK, or `flext` headers to avoid collisions with `BlkDsp::min()`/`BlkDsp::max()`.
- **Real-time safety:** For audio callbacks, avoid per-call heap allocations by using the 6-parameter `BlkDsp::fir(..., float* work)` overloads (`work[0..order-1]`) and the real-time-safe `AudioAnalysis` overloads (`fundamental`, `lpanalyze`, gliding `lplsynth`, `lpctolsf`, static & gliding `lpssynth`, `mqtracks`, `spectomfcc`, `matchingpursuit`) sized via their `*_worksize()` helpers.
- **Multithreading and copyability:** Single-producer/single-consumer synchronization in `AudioFile` and `AudioSynth` (`WaveOsc`, `Envelope`, `FMOsc`, `VAOsc`, `RawSawOsc`) uses C++11 `std::atomic` (safe on ARM64 and other weak memory-ordering architectures); arbitrary concurrent multi-writer access still requires external synchronization (e.g., `std::mutex`). Note that `AudioFile` and these `AudioSynth` classes are non-copyable.

## License and Attribution

- **ICST DSP Library**: Released under the **BSD 2-Clause License** (see [LICENSE](LICENSE)).
  - **Original author**: Beat Frei, ICST, Zurich University of the Arts — Copyright © 2008–2010, Zurich University of the Arts, Beat Frei.
  - **Maintenance & modernization**: Stefano Papetti, ICST, Zurich University of the Arts — Copyright © 2011–2026, Zurich University of the Arts, Stefano Papetti.
  - **Modernization tooling note**: From `v1.2.2` onward, modernization work (code auditing, bug fixes, regression tests, and Doxygen migration) was carried out with the assistance of AI coding tools under human architectural direction and verified via automated CI (CTest, ASan/UBSan, and strict Doxygen).
- **Ooura FFT (`src/fftooura.h`, `src/fftoourad.cpp`, `src/fftoouraf.cpp`)**: Copyright © 1996–2001 Takuya Ooura. Permissively licensed for any use (including commercial) without fee; see the header comment in `src/fftooura.h` for details.
