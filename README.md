# ICST DSP Library (`icst-dsplib`)

[![CI](https://github.com/ZHdK-ICST/icst-dsplib/actions/workflows/ci.yml/badge.svg)](https://github.com/ZHdK-ICST/icst-dsplib/actions/workflows/ci.yml)
[![Docs](https://github.com/ZHdK-ICST/icst-dsplib/actions/workflows/docs.yml/badge.svg)](https://zhdk-icst.github.io/icst-dsplib/)

C++ digital signal processing library originally developed by **Beat Frei** at the **Institute for Computer Music and Sound Technology (ICST)**, Zurich University of the Arts (ZHdK), with subsequent maintenance and examples by **Stefano Papetti**.

The library provides ~380 routines optimized for real-time audio and measurement applications (with optional SSE2 intrinsics) across general block signal processing, specialized math, audio analysis, audio synthesis, neural networks, audio file I/O, and Windows-only 2D visualization (`Chart`).

**API Documentation:** [https://zhdk-icst.github.io/icst-dsplib/](https://zhdk-icst.github.io/icst-dsplib/) (generated from header docstrings and `docs/overview.md` via `docs/Doxyfile`).

## Repository Structure

- `src/` — Core C++ library headers and implementation files (`namespace icstdsp`).
- `docs/` — Doxygen configuration (`docs/Doxyfile`) and library overview (`docs/overview.md`), published to [GitHub Pages](https://zhdk-icst.github.io/icst-dsplib/).
- `examples/basic/` — Minimal standalone C++ example (`main.cpp`).

## Version History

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
- **Real-time safety:** The 5-parameter `BlkDsp::fir()` overloads dynamically allocate and free a temporary buffer on each call; use the 6-parameter `BlkDsp::fir(..., float* work)` overloads with a caller-supplied scratch buffer (`work[0..order-1]`) for real-time audio callbacks.
- **Multithreading and copyability:** Single-producer/single-consumer synchronization in `AudioFile` and `AudioSynth` (`WaveOsc`, `Envelope`, `FMOsc`, `VAOsc`, `RawSawOsc`) uses C++11 `std::atomic` (safe on ARM64 and other weak memory-ordering architectures); arbitrary concurrent multi-writer access still requires external synchronization (e.g., `std::mutex`). Note that `AudioFile` and these `AudioSynth` classes are non-copyable.

## License and Attribution

- **ICST DSP Library**: Released under the **BSD 2-Clause License** (see [LICENSE](LICENSE)).
  - **Original author**: Beat Frei, ICST, Zurich University of the Arts — Copyright © 2008–2010, Zurich University of the Arts, Beat Frei.
  - **Maintenance & modernization**: Stefano Papetti, ICST, Zurich University of the Arts — Copyright © 2011–2026, Zurich University of the Arts, Stefano Papetti.
- **Ooura FFT (`src/fftooura.h`, `src/fftoourad.cpp`, `src/fftoouraf.cpp`)**: Copyright © 1996–2001 Takuya Ooura. Permissively licensed for any use (including commercial) without fee; see the header comment in `src/fftooura.h` for details.
