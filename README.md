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

- **`v1.3.2`** (2026, Stefano Papetti): Hardened `Neuro` (`PCA::ica` live-audio convergence & zero-collapse guards, `PCA::pcomp` accuracy & rank detection, and `Neurons`/`Axons`/`Kohonen` memory-safety fixes) with expanded regression tests.
- **`v1.3.1`** (2026, Stefano Papetti): Real-time-safe `AudioAnalysis` overloads (`*_worksize()`), extensive bug fixes and UB hardening across `AudioSynth`, `AudioAnalysis`, `BlkDsp`/`CircBuffer`, `SpecMath`, and `AudioFile`, expanded regression tests, and `TODO.md`.
- **`v1.3.0`** (2026, Stefano Papetti): Real-time-safe `BlkDsp::fir()` overloads, C++11 `std::atomic` SPSC synchronization, Doxygen API documentation & GitHub Pages deployment, and expanded CTest coverage.
- **`v1.2.2`** (2026, Stefano Papetti): CMake build system, cross-platform portability fixes, CTest suite, and multi-platform GitHub Actions CI.
- **`v1.2.1` (`v1.2a`)** (2012–2017, Stefano Papetti): `fundamental()`/`<cstring>` fixes, filter documentation clarifications, class diagram, and usage examples.
- **`v1.2.0`** (2010, Beat Frei): Original public release (`ICST_DSP_Library_WinMac_V1.2.zip`).

See [CHANGELOG.md](https://github.com/ZHdK-ICST/icst-dsplib/blob/main/CHANGELOG.md) for the full, detailed release history.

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
