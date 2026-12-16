# ICST DSP Library (`icst-dsplib`) — Backlog & Roadmap

This file tracks deferred low-priority audit findings and future roadmap items beyond `v1.3.1`.

## Deferred Audit Items (Low-Priority / Non-RT / Adversarial Edge Cases)

- **Offline `BlkDsp` edge cases:**
  - `BlkDsp::freqs`, `BlkDsp::gdels`, and `BlkDsp::chi2test`: avoid mutating caller input arrays where unexpected, or document/copy internally.
  - `BlkDsp::grubbs` and `BlkDsp::polyfit`: guard degenerate/singular inputs so they do not silently return `NaN`.
  - `BlkDsp::minvmulm` and `BlkDsp::getsize`: fix temporary buffer leaks on early error paths.
  - `BlkDsp::lu`: add zero/near-zero pivot checks to avoid division by zero on singular matrices.
- **`AudioFile` adversarial/fuzzed overflow hardening:**
  - Guard crafted >2 GiB / `0x80000001` chunk headers and integer multiplication overflows (`nsize * nchannels`, `psize * pchannels`).
  - Handle trailing chunks cleanly in `AudioFile::AppendWave` and guard `blockalign` / `avgbps` overflow in `AudioFile::SaveWave`.
- **SSE2 vs. scalar extreme-edge parity:**
  - Align extreme/edge-case behavior between x86 SSE2 and scalar paths in `BlkDsp::prune`, `BlkDsp::cpxarg`, `BlkDsp::finv`, `BlkDsp::cpxinv`, and `SpecMath::qdtanh(|x| > 4.6e6)`.

## Future Roadmap

- **FFT & SIMD evaluation:**
  - Optional [PFFFT](https://bitbucket.org/jpommier/pffft/) backend and ARM64 vs. x86_64 benchmarking (plus evaluating [SIMDe](https://github.com/simd-everywhere/simde) if warranted).
- **Companion external packages:**
  - Downstream Max, Pure Data, and potentially SuperCollider companion repositories (`icst-dsplib-max`, `icst-dsplib-pd`, etc.) built on top of `icst::dsp`.
- **Characterization & benchmarks:**
  - Reproducible aliasing, harmonic distortion, and numerical accuracy measurements across oscillators, filters, and spectral/LPC routines.
