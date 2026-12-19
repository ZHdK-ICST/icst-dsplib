// test_core.cpp
//
// This code is part of the ICST DSP Library. It is released under the
// 2-clause BSD license.
// Copyright (c) 2011-2026, Zurich University of the Arts, Stefano Papetti.
// All rights reserved.

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <thread>
#include <vector>

#include "Common.h"
#include "AudioAnalysis.h"
#include "AudioFile.h"
#include "AudioSynth.h"
#include "BlkDsp.h"
#include "Neuro.h"
#include "SpecMath.h"

using namespace icstdsp;

namespace {

constexpr float kPi = 3.14159265358979323846f;

std::string make_temp_path(const char* filename) {
    const char* tmp = nullptr;
#ifdef _WIN32
    tmp = std::getenv("TEMP");
    if (!tmp || tmp[0] == '\0') {
        tmp = std::getenv("TMP");
    }
    if (!tmp || tmp[0] == '\0') {
        tmp = ".";
    }
#else
    tmp = std::getenv("TMPDIR");
    if (!tmp || tmp[0] == '\0') {
        tmp = "/tmp";
    }
#endif
    std::string path(tmp);
    if (!path.empty() && path.back() != '/' && path.back() != '\\') {
        path += '/';
    }
    path += filename;
    return path;
}

void check(bool cond, const char* expr, int line) {
    if (!cond) {
        std::fprintf(stderr, "Test assertion failed at line %d: %s\n", line, expr);
        std::abort();
    }
}
#define CHECK(expr) check((expr), #expr, __LINE__)

bool all_finite(const std::vector<float>& v) {
    for (float x : v) {
        if (!std::isfinite(x)) {
            return false;
        }
    }
    return true;
}

float rms_energy(const std::vector<float>& v) {
    double sum = 0.0;
    for (float x : v) {
        sum += static_cast<double>(x) * static_cast<double>(x);
    }
    return static_cast<float>(std::sqrt(sum / static_cast<double>(v.size())));
}

void test_blkdsp() {
    // 1. realfft / realifft round-trip
    constexpr int N = 256;
    std::vector<float> orig(N);
    for (int i = 0; i < N; ++i) {
        orig[i] = std::sin(2.0f * kPi * 5.0f * i / N) +
                  0.5f * std::cos(2.0f * kPi * 17.0f * i / N);
    }
    std::vector<float> buf = orig;
    BlkDsp::realfft(buf.data(), N);
    BlkDsp::realifft(buf.data(), N);
    for (int i = 0; i < N; ++i) {
        CHECK(std::fabs(buf[i] - orig[i]) < 1e-4f);
    }

    // 2. dct / idct and dst / idst round-trips
    buf = orig;
    BlkDsp::dct(buf.data(), N);
    BlkDsp::idct(buf.data(), N);
    for (int i = 0; i < N; ++i) {
        CHECK(std::fabs(buf[i] - orig[i]) < 1e-4f);
    }

    buf = orig;
    BlkDsp::dst(buf.data(), N);
    BlkDsp::idst(buf.data(), N);
    for (int i = 0; i < N; ++i) {
        CHECK(std::fabs(buf[i] - orig[i]) < 1e-4f);
    }

    // 3. Basic vector ops: set, add, mul, rms
    std::vector<float> a(64), b(64);
    BlkDsp::set(a.data(), 2.0f, static_cast<int>(a.size()));
    BlkDsp::set(b.data(), 3.0f, static_cast<int>(b.size()));
    BlkDsp::add(a.data(), b.data(), static_cast<int>(a.size())); // a = 5.0
    BlkDsp::mul(a.data(), 0.5f, static_cast<int>(a.size()));     // a = 2.5
    CHECK(std::fabs(a[0] - 2.5f) < 1e-6f);
    CHECK(std::fabs(BlkDsp::rms(a.data(), static_cast<int>(a.size())) - 2.5f) < 1e-5f);

    // 4. conv & ccorr
    std::vector<float> conv_d = {1.0f, 2.0f, 3.0f, 0.0f, 0.0f};
    std::vector<float> conv_r = {1.0f, 1.0f};
    BlkDsp::conv(conv_d.data(), conv_r.data(), 3, 2);
    CHECK(std::fabs(conv_d[0] - 1.0f) < 1e-6f);
    CHECK(std::fabs(conv_d[1] - 3.0f) < 1e-6f);
    CHECK(std::fabs(conv_d[2] - 5.0f) < 1e-6f);
    CHECK(std::fabs(conv_d[3] - 3.0f) < 1e-6f);

    std::vector<float> xc_d = {1.0f, 2.0f, 3.0f, 4.0f};
    std::vector<float> xc_r = {1.0f, 2.0f};
    BlkDsp::ccorr(xc_d.data(), xc_r.data(), 4, 2, 3);
    CHECK(std::fabs(xc_d[0] - 5.0f) < 1e-5f);  // 1*1 + 2*2
    CHECK(std::fabs(xc_d[1] - 8.0f) < 1e-5f);  // 2*1 + 3*2
    CHECK(std::fabs(xc_d[2] - 11.0f) < 1e-5f); // 3*1 + 4*2

    // 5. Static FIR filter (float and double coefficients)
    std::vector<float> fir_f = {1.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float fb[3] = {0.25f, 0.5f, 0.25f};
    float fc[2] = {0.0f, 0.0f};
    BlkDsp::fir(fir_f.data(), static_cast<int>(fir_f.size()), fb, 2, fc);
    CHECK(std::fabs(fir_f[0] - 0.25f) < 1e-6f);
    CHECK(std::fabs(fir_f[1] - 0.50f) < 1e-6f);
    CHECK(std::fabs(fir_f[2] - 0.25f) < 1e-6f);
    CHECK(std::fabs(fir_f[3]) < 1e-6f);

    std::vector<float> fir_d = {1.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    double db[3] = {0.25, 0.5, 0.25};
    float dc[2] = {0.0f, 0.0f};
    BlkDsp::fir(fir_d.data(), static_cast<int>(fir_d.size()), db, 2, dc);
    CHECK(std::fabs(fir_d[0] - 0.25f) < 1e-6f);
    CHECK(std::fabs(fir_d[1] - 0.50f) < 1e-6f);
    CHECK(std::fabs(fir_d[2] - 0.25f) < 1e-6f);
    CHECK(std::fabs(fir_d[3]) < 1e-6f);

    // 5b. Bit-exact equivalence between 5-arg and 6-arg (real-time-safe) BlkDsp::fir
    {
        constexpr int kOrder = 6;
        float bf[kOrder + 1] = {0.1f, -0.25f, 0.4f, 0.5f, -0.15f, 0.08f, -0.03f};
        double bd[kOrder + 1] = {0.1, -0.25, 0.4, 0.5, -0.15, 0.08, -0.03};
        // Exercise both size < order (block 0: 4 samples) and size >= order (block 1: 37 samples)
        const int block_sizes[2] = {4, 37};
        float c5f[kOrder] = {}, c6f[kOrder] = {}, workf[kOrder] = {};
        float c5d[kOrder] = {}, c6d[kOrder] = {}, workd[kOrder] = {};
        int sample_idx = 0;
        for (int blk = 0; blk < 2; ++blk) {
            int n = block_sizes[blk];
            std::vector<float> in(n);
            for (int i = 0; i < n; ++i, ++sample_idx) {
                in[i] = std::sin(0.17f * static_cast<float>(sample_idx)) +
                        0.3f * std::cos(0.53f * static_cast<float>(sample_idx));
            }
            std::vector<float> f5 = in, f6 = in;
            BlkDsp::fir(f5.data(), n, bf, kOrder, c5f);
            BlkDsp::fir(f6.data(), n, bf, kOrder, c6f, workf);
            for (int i = 0; i < n; ++i) {
                CHECK(f5[i] == f6[i]);
            }
            for (int i = 0; i < kOrder; ++i) {
                CHECK(c5f[i] == c6f[i]);
            }

            std::vector<float> d5 = in, d6 = in;
            BlkDsp::fir(d5.data(), n, bd, kOrder, c5d);
            BlkDsp::fir(d6.data(), n, bd, kOrder, c6d, workd);
            for (int i = 0; i < n; ++i) {
                CHECK(d5[i] == d6[i]);
            }
            for (int i = 0; i < kOrder; ++i) {
                CHECK(c5d[i] == c6d[i]);
            }
        }
        // Edge cases: size <= 0 or order <= 0 must be safe no-ops
        float edge_buf[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        BlkDsp::fir(edge_buf, 0, bf, kOrder, c6f, workf);
        BlkDsp::fir(edge_buf, -3, bf, kOrder, c6f, workf);
        BlkDsp::fir(edge_buf, 4, bf, 0, c6f, workf);
        BlkDsp::fir(edge_buf, 4, bf, -2, c6f, workf);
        BlkDsp::fir(edge_buf, 0, bd, kOrder, c6d, workd);
        BlkDsp::fir(edge_buf, 4, bd, 0, c6d, workd);
        BlkDsp::fir(edge_buf, 0, bf, kOrder, c5f);
        BlkDsp::fir(edge_buf, 4, bf, 0, c5f);
        BlkDsp::fir(edge_buf, 0, bd, kOrder, c5d);
        BlkDsp::fir(edge_buf, 4, bd, 0, c5d);
        CHECK(edge_buf[0] == 1.0f && edge_buf[3] == 4.0f);
    }

    // 6. Static biquad filter (1st-order lowpass expressed as biquad)
    std::vector<float> sig(128, 1.0f);
    double ba[3] = {1.0, -0.5, 0.0};
    double bb[3] = {0.5, 0.0, 0.0};
    double bc[2] = {0.0, 0.0};
    BlkDsp::biquad(sig.data(), static_cast<int>(sig.size()), ba, bb, bc);
    CHECK(all_finite(sig));
    CHECK(std::fabs(sig.back() - 1.0f) < 1e-4f); // DC gain = 0.5 / (1 - 0.5) = 1.0

    // 7. Static all-pole IIR filter: H(z) = 1 / (1 - 0.5 z^-1)
    std::vector<float> imp(64, 0.0f);
    imp[0] = 1.0f;
    double ia[2] = {1.0, -0.5};
    double ic[1] = {0.0};
    BlkDsp::iir(imp.data(), static_cast<int>(imp.size()), ia, 1, ic);
    CHECK(all_finite(imp));
    for (int i = 0; i < 8; ++i) {
        float expected = std::pow(0.5f, static_cast<float>(i));
        CHECK(std::fabs(imp[i] - expected) < 1e-5f);
    }

    // 8. Median filters (med3 & med5) remove isolated spikes
    std::vector<float> m3 = {1.0f, 1.0f, 100.0f, 1.0f, 1.0f, 1.0f};
    float m3c[2] = {1.0f, 1.0f};
    BlkDsp::med3(m3.data(), static_cast<int>(m3.size()), m3c);
    CHECK(std::fabs(m3[2] - 1.0f) < 1e-6f);

    std::vector<float> m5 = {2.0f, 2.0f, 2.0f, 99.0f, 2.0f, 2.0f, 2.0f};
    float m5c[4] = {2.0f, 2.0f, 2.0f, 2.0f};
    BlkDsp::med5(m5.data(), static_cast<int>(m5.size()), m5c);
    CHECK(std::fabs(m5[3] - 2.0f) < 1e-6f);

    // 9. Basic statistics: mean, var, median
    std::vector<float> stats = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f};
    CHECK(std::fabs(BlkDsp::mean(stats.data(), 5) - 3.0f) < 1e-6f);
    CHECK(std::fabs(BlkDsp::var(stats.data(), 5) - 2.5f) < 1e-5f);
    std::vector<float> stats_med = {5.0f, 1.0f, 4.0f, 2.0f, 3.0f};
    CHECK(std::fabs(BlkDsp::median(stats_med.data(), 5) - 3.0f) < 1e-6f);

    // 10. CircBuffer write / read / passive read / wrap-around
    CircBuffer cb(8);
    CHECK(cb.GetWriteSize() == 8);
    CHECK(cb.GetReadSize() == 0);
    float in1[5] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f};
    CHECK(cb.Write(in1, 5));
    CHECK(cb.GetReadSize() == 5);
    float peek[2] = {0.0f, 0.0f};
    CHECK(cb.ReadPassive(peek, 2, 1));
    CHECK(std::fabs(peek[0] - 2.0f) < 1e-6f && std::fabs(peek[1] - 3.0f) < 1e-6f);
    float out1[3] = {};
    CHECK(cb.Read(out1, 3));
    CHECK(std::fabs(out1[0] - 1.0f) < 1e-6f && std::fabs(out1[2] - 3.0f) < 1e-6f);
    float in2[6] = {6.0f, 7.0f, 8.0f, 9.0f, 10.0f, 11.0f};
    CHECK(cb.Write(in2, 6)); // wraps around internal buffer
    float out2[8] = {};
    CHECK(cb.Read(out2, 8));
    CHECK(std::fabs(out2[0] - 4.0f) < 1e-6f && std::fabs(out2[7] - 11.0f) < 1e-6f);

    std::printf("[PASS] BlkDsp + CircBuffer\n");
}

void test_blkdsp_wave1() {
    // 1. BlkDsp::delay: cp wrap-around when x + size == n
    {
        float d[4] = {}, c[4] = {};
        int cp = 0;
        float b1[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float b2[4] = {5.0f, 6.0f, 7.0f, 8.0f};
        BlkDsp::delay(d, b1, 4, c, cp, 4);
        CHECK(cp == 0);
        for (int i = 0; i < 4; ++i) {
            CHECK(d[i] == 0.0f);
        }
        BlkDsp::delay(d, b2, 4, c, cp, 4);
        CHECK(cp == 0);
        for (int i = 0; i < 4; ++i) {
            CHECK(d[i] == b1[i]);
        }

        float d8[4] = {}, c8[8] = {};
        int cp8 = 0;
        float in8[4][4] = {
            {1.0f, 2.0f, 3.0f, 4.0f},
            {5.0f, 6.0f, 7.0f, 8.0f},
            {9.0f, 10.0f, 11.0f, 12.0f},
            {13.0f, 14.0f, 15.0f, 16.0f}
        };
        BlkDsp::delay(d8, in8[0], 4, c8, cp8, 8);
        BlkDsp::delay(d8, in8[1], 4, c8, cp8, 8);
        CHECK(cp8 == 0);
        BlkDsp::delay(d8, in8[2], 4, c8, cp8, 8);
        for (int i = 0; i < 4; ++i) { CHECK(d8[i] == in8[0][i]); }
        BlkDsp::delay(d8, in8[3], 4, c8, cp8, 8);
        for (int i = 0; i < 4; ++i) { CHECK(d8[i] == in8[1][i]); }
    }

    // 2. CircBuffer: guards, sentinel off-by-one, ReadPassive wraparound & bounds
    {
        CircBuffer cb0(0);
        float tmp[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        CHECK(cb0.GetReadSize() == 0);
        CHECK(cb0.GetWriteSize() == 0);
        CHECK(!cb0.Write(tmp, 1));
        CHECK(!cb0.Read(tmp, 1));
        CHECK(!cb0.ReadPassive(tmp, 1, 0));
        CHECK(cb0.Write(nullptr, 0));
        CHECK(cb0.Read(nullptr, 0));
        CHECK(cb0.ReadPassive(nullptr, 0, 0));

        CircBuffer cb(8);
        CHECK(!cb.Write(tmp, -1));
        CHECK(!cb.Read(tmp, -1));
        CHECK(!cb.ReadPassive(tmp, -1, 0));

        float buf9[9] = {1, 2, 3, 4, 5, 6, 7, 8, 9};
        float buf8[8] = {1, 2, 3, 4, 5, 6, 7, 8};
        float buf100[100] = {};
        CHECK(!cb.Write(buf9, 9));
        CHECK(cb.Write(buf8, 8));
        CHECK(cb.GetReadSize() == 8);
        CHECK(cb.GetWriteSize() == 0);
        CHECK(!cb.Write(buf8, 1));
        CHECK(!cb.Write(buf100, 100));
        CHECK(!cb.Read(buf9, 9));

        // Non-wrap sentinel check: rptr=5, wptr=0 -> GetWriteSize() == 4
        CircBuffer cb_nw(8);
        CHECK(cb_nw.Write(buf8, 5));
        float r5[5] = {};
        CHECK(cb_nw.Read(r5, 5));
        CHECK(cb_nw.Write(buf8, 4)); // wptr wraps to 0 (5+4=9 -> 0)
        CHECK(cb_nw.GetWriteSize() == 4);
        CHECK(!cb_nw.Write(buf8, 5));

        // ReadPassive wraparound + bounds: rptr=7, wptr=5 on bsize=9
        CircBuffer cb2(8);
        CHECK(cb2.Write(buf8, 7));
        float r7[7] = {};
        CHECK(cb2.Read(r7, 7));
        float vals[7] = {10, 20, 30, 40, 50, 60, 70};
        CHECK(cb2.Write(vals, 7));
        CHECK(cb2.GetReadSize() == 7 && cb2.GetWriteSize() == 1);

        float peek[3] = {};
        CHECK(cb2.ReadPassive(peek, 2, 3));
        CHECK(peek[0] == 40.0f && peek[1] == 50.0f);
        CHECK(cb2.ReadPassive(peek, 3, 1));
        CHECK(peek[0] == 20.0f && peek[1] == 30.0f && peek[2] == 40.0f);
        CHECK(cb2.ReadPassive(peek, 1, -1));
        CHECK(!cb2.ReadPassive(peek, 1, -2));
        CHECK(!cb2.ReadPassive(peek, 1, 7));
        CHECK(!cb2.ReadPassive(peek, 2, 6));
        CHECK(!cb2.ReadPassive(peek, 1, INT_MAX));
        CHECK(!cb2.ReadPassive(peek, 1, INT_MIN));
    }

    // 3. BlkDsp::med3: size == 1 must not touch d[1], size <= 0 is no-op
    {
        float guard_buf[2] = {5.0f, 999.0f};
        float c1[2] = {1.0f, 2.0f};
        BlkDsp::med3(guard_buf, 1, c1);
        CHECK(guard_buf[1] == 999.0f);
        BlkDsp::med3(nullptr, 0, c1);

        std::vector<float> blk = {1.0f, 100.0f, 3.0f, 2.0f, 50.0f, 4.0f};
        std::vector<float> sbs = blk;
        float cb[2] = {0.5f, 1.5f}, cs[2] = {0.5f, 1.5f};
        BlkDsp::med3(blk.data(), 6, cb);
        for (int i = 0; i < 6; ++i) {
            BlkDsp::med3(sbs.data() + i, 1, cs);
            CHECK(std::fabs(blk[i] - sbs[i]) < 1e-6f);
        }
        CHECK(std::fabs(cb[0] - cs[0]) < 1e-6f && std::fabs(cb[1] - cs[1]) < 1e-6f);
    }

    // 4. BlkDsp::biquad: size <= 0 guard; iir1/viir1/biquad thread_local RNG
    {
        double ba[3] = {1.0, -0.5, 0.0};
        double bb[3] = {0.5, 0.0, 0.0};
        double bc[2] = {1.25, -0.75};
        BlkDsp::biquad(nullptr, 0, ba, bb, bc);
        BlkDsp::biquad(nullptr, -2, ba, bb, bc);
        CHECK(bc[0] == 1.25 && bc[1] == -0.75);

        auto worker = [&]() {
            float a1[2] = {1.0f, -0.5f}, b1[2] = {0.5f, 0.0f};
            float ae[2] = {1.0f, -0.4f}, be[2] = {0.6f, 0.0f};
            double qa[3] = {1.0, -0.5, 0.0}, qb[3] = {0.5, 0.0, 0.0};
            for (int it = 0; it < 50; ++it) {
                std::vector<float> d1(64, 1.0f), d2(64, 1.0f), d3(64, 1.0f);
                float c1[1] = {0.0f}, c2[1] = {0.0f};
                double qc[2] = {0.0, 0.0};
                BlkDsp::iir1(d1.data(), 64, a1, b1, c1);
                BlkDsp::viir1(d2.data(), 64, a1, ae, b1, be, c2);
                BlkDsp::biquad(d3.data(), 64, qa, qb, qc);
                CHECK(all_finite(d1) && all_finite(d2) && all_finite(d3));
            }
        };
        std::thread t1(worker), t2(worker);
        t1.join();
        t2.join();
    }

    // 5. BlkDsp::realtocpx & select: NULL pointer combinations
    {
        float cpxbuf[8] = {1, 2, 3, 4, 5, 6, 7, 8};
        BlkDsp::realtocpx(cpxbuf, nullptr, nullptr, 4);
        for (float v : cpxbuf) { CHECK(v == 0.0f); }
        float re[4] = {1, 2, 3, 4}, im[4] = {5, 6, 7, 8};
        BlkDsp::realtocpx(cpxbuf, re, nullptr, 4);
        CHECK(cpxbuf[0] == 1.0f && cpxbuf[1] == 0.0f && cpxbuf[6] == 4.0f && cpxbuf[7] == 0.0f);
        BlkDsp::realtocpx(cpxbuf, nullptr, im, 4);
        CHECK(cpxbuf[0] == 0.0f && cpxbuf[1] == 5.0f && cpxbuf[6] == 0.0f && cpxbuf[7] == 8.0f);
        BlkDsp::realtocpx(cpxbuf, re, im, 4);
        CHECK(cpxbuf[0] == 1.0f && cpxbuf[1] == 5.0f && cpxbuf[6] == 4.0f && cpxbuf[7] == 8.0f);
        BlkDsp::realtocpx(nullptr, nullptr, nullptr, 0);

        float sd[4] = {10, 20, 30, 40};
        float sel[4] = {1, -1, 1, -1};
        float sa[4] = {}, sb[4] = {};
        int ia[4] = {}, ib[4] = {};
        CHECK(BlkDsp::select(sd, sel, nullptr, nullptr, nullptr, nullptr, 4) == 2);
        CHECK(BlkDsp::select(sd, sel, nullptr, sb, nullptr, nullptr, 4) == 2);
        CHECK(BlkDsp::select(sd, sel, sa, sb, ia, nullptr, 4) == 2);
        CHECK(sa[0] == 10.0f && sa[1] == 30.0f && sb[0] == 20.0f && sb[1] == 40.0f);
        CHECK(ia[0] == 0 && ia[1] == 2);
        CHECK(BlkDsp::select(sd, sel, nullptr, sb, ia, nullptr, 4) == 2);
        CHECK(BlkDsp::select(sd, sel, sa, nullptr, nullptr, ib, 4) == 2);
        CHECK(BlkDsp::select(sd, sel, sa, sb, ia, ib, 4) == 2);
        CHECK(ib[0] == 1 && ib[1] == 3);
    }

    std::printf("[PASS] BlkDsp Wave 1 regression tests\n");
}

void test_specmath() {
    // 1. Fast approximations within documented accuracy bounds
    CHECK(std::fabs(SpecMath::fexp(1.0f) - std::exp(1.0f)) < 1e-4f);
    CHECK(std::fabs(SpecMath::qdexp(2.0f) - std::exp(2.0f)) < 2e-3f);
    CHECK(std::fabs(SpecMath::qdtanh(0.5f) - std::tanh(0.5f)) < 0.04f);
    CHECK(std::fabs(SpecMath::qdatan2f(1.0f, 1.0f) - (kPi * 0.25f)) < 0.08f);

    // 2. Special functions
    CHECK(std::fabs(SpecMath::erf(0.0)) < 1e-12);
    CHECK(std::fabs(SpecMath::erf(1.0) - std::erf(1.0)) < 1e-6);
    CHECK(std::fabs(SpecMath::asinh(1.5) - std::asinh(1.5)) < 1e-6);

    // 3. Fast double-to-int conversions & split
    CHECK(SpecMath::fdtoi(3.6) == 4);
    CHECK(SpecMath::fdtoi(-3.6) == -4);
    CHECK(SpecMath::ffdtoi(3.9) == 3);
    double val = 12.75;
    int ipart = SpecMath::fsplit(val);
    CHECK(ipart == 12);
    CHECK(std::fabs(val - 0.75) < 1e-12);

    // 4. Filter design: dsbiquad + stoz (bilinear z-transform of 2nd-order LP)
    constexpr float kFs = 44100.0f;
    float fc = 1000.0f;
    float q = 0.70710678f;
    SpecMath::fqlowpass(&fc, fc, 1, kFs);
    float sa[3] = {0.0f, 0.0f, 1.0f};
    float sb[3] = {0.0f, 0.0f, 0.0f};
    SpecMath::dsbiquad(sa, sb, fc, q, 0); // lowpass
    double za[3] = {}, zb[3] = {};
    SpecMath::stoz(za, zb, sa, sb, 2, kFs);
    // DC gain H(1) = (b0+b1+b2)/(1+a1+a2) should be ~1.0 for LP
    double dc_gain = (zb[0] + zb[1] + zb[2]) / (1.0 + za[1] + za[2]);
    CHECK(std::isfinite(dc_gain) && std::fabs(dc_gain - 1.0) < 1e-4);

    // 5. Polynomials: roots & roottops ( (x - 1)(x - 2) = x^2 - 3x + 2 )
    float pcoef[3] = {2.0f, -3.0f, 1.0f};
    float rts[4] = {};
    int nroots = SpecMath::roots(pcoef, rts, 2);
    CHECK(nroots == 2);
    double cre[3] = {}, cim[3] = {};
    SpecMath::roottops(cre, cim, rts, 2);
    CHECK(std::fabs(cre[0] - 2.0) < 1e-4);
    CHECK(std::fabs(cre[1] + 3.0) < 1e-4);
    CHECK(std::fabs(cre[2] - 1.0) < 1e-4);
    CHECK(std::fabs(cim[0]) < 1e-4 && std::fabs(cim[1]) < 1e-4);

    // 6. Interpolation: fitlin & fitcubic
    float lin_y[2] = {10.0f, 20.0f};
    CHECK(std::fabs(SpecMath::fitlin(lin_y, 0.25f) - 12.5f) < 1e-6f);
    float cub_y[4] = {0.0f, 1.0f, 2.0f, 3.0f};
    CHECK(std::fabs(SpecMath::fitcubic(cub_y, 0.5f) - 1.5f) < 1e-5f);

    // 7. Chebyshev polynomials T0..T5 (regression test for uninitialized temp[])
    const double expected_t[6][6] = {
        { 1.0,  0.0,  0.0,   0.0, 0.0,  0.0}, // T0(x) = 1
        { 0.0,  1.0,  0.0,   0.0, 0.0,  0.0}, // T1(x) = x
        {-1.0,  0.0,  2.0,   0.0, 0.0,  0.0}, // T2(x) = 2x^2 - 1
        { 0.0, -3.0,  0.0,   4.0, 0.0,  0.0}, // T3(x) = 4x^3 - 3x
        { 1.0,  0.0, -8.0,   0.0, 8.0,  0.0}, // T4(x) = 8x^4 - 8x^2 + 1
        { 0.0,  5.0,  0.0, -20.0, 0.0, 16.0}, // T5(x) = 16x^5 - 20x^3 + 5x
    };
    for (int deg = 0; deg <= 5; ++deg) {
        double c[6] = {99.0, 99.0, 99.0, 99.0, 99.0, 99.0};
        SpecMath::chebypoly(c, deg);
        for (int k = 0; k <= deg; ++k) {
            CHECK(std::fabs(c[k] - expected_t[deg][k]) < 1e-12);
        }
    }

    std::printf("[PASS] SpecMath\n");
}

void test_specmath_wave2() {
    // 1. dzbilin (type == 5, highshelf) empirical freqz check at fc=0.05, gain=+12 dB
    {
        float af[2] = {}, bf[2] = {};
        SpecMath::dzbilin(af, bf, 0.05f, 5, 12.0f);
        double ad[2] = {af[0], af[1]};
        double bd[2] = {bf[0], bf[1]};
        float freqs[4] = {0.0005f, 0.05f, 0.45f, 0.4995f};
        float mag[4] = {}, phase[4] = {};
        BlkDsp::freqz(mag, phase, freqs, 4, ad, 1, bd, 1);
        float db[4] = {};
        for (int i = 0; i < 4; ++i) {
            db[i] = 20.0f * std::log10(std::max(1e-12f, mag[i]));
        }
        std::printf("  [dzbilin highshelf fc=0.05 +12dB] f=0.0005: %.3f dB, f=0.05: %.3f dB, f=0.45: %.3f dB, f=0.4995: %.3f dB\n",
                    db[0], db[1], db[2], db[3]);
        std::fflush(stdout);
        CHECK(std::fabs(db[0] - 0.0f) < 0.2f);
        CHECK(std::fabs(db[1] - 6.0f) < 0.2f);
        CHECK(db[2] > 11.5f);
        CHECK(std::fabs(db[3] - 12.0f) < 0.2f);
    }

    // 2. roots(double*, float*, int): preserve returned count & copy only 2*n values
    {
        double c3[4] = {2.0, -3.0, 1.0, 0.0};
        float r3[6] = {99.0f, 99.0f, 99.0f, 99.0f, 99.0f, 99.0f};
        int n3 = SpecMath::roots(c3, r3, 3);
        CHECK(n3 == 2);
        CHECK(r3[4] == 99.0f && r3[5] == 99.0f);
        CHECK((std::fabs(r3[0] - 1.0f) < 1e-4f && std::fabs(r3[2] - 2.0f) < 1e-4f) ||
              (std::fabs(r3[0] - 2.0f) < 1e-4f && std::fabs(r3[2] - 1.0f) < 1e-4f));

        double c2[3] = {2.0, -3.0, 1.0};
        float r2[4] = {};
        CHECK(SpecMath::roots(c2, r2, 2) == 2);
    }

    // 3. chebyapprox: size <= 1, maxi == 0, upper-bound y[j+1]
    {
        double c[5] = {1.0, 1.0, 1.0, 1.0, 1.0};
        std::vector<float> zeros(16, 0.0f);
        float err0 = SpecMath::chebyapprox(c, 4, zeros.data(), 16);
        CHECK(std::isfinite(err0) && err0 == 0.0f);

        float single_y[1] = {3.5f};
        float err1 = SpecMath::chebyapprox(c, 4, single_y, 1);
        CHECK(std::isfinite(err1) && err1 == 0.0f);
        CHECK(std::fabs(c[0] - 3.5) < 1e-12 && c[1] == 0.0 && c[4] == 0.0);

        float err_empty = SpecMath::chebyapprox(c, 4, nullptr, 0);
        CHECK(std::isfinite(err_empty) && err_empty == 0.0f && c[0] == 0.0);

        std::vector<float> big_y(4096);
        for (int i = 0; i < 4096; ++i) {
            double x = -1.0 + 2.0 * i / 4095.0;
            big_y[i] = static_cast<float>(x * x);
        }
        float err_big = SpecMath::chebyapprox(c, 4, big_y.data(), 4096);
        CHECK(std::isfinite(err_big) && err_big < 1e-3f);
    }

    // 4. fqbessel, fqbutter, fqcheby: d <= 0 guards
    {
        float f[1] = {42.0f}, q[1] = {42.0f};
        SpecMath::fqbessel(f, q, 0);
        SpecMath::fqbessel(f, q, -2);
        SpecMath::fqbutter(f, q, 0);
        SpecMath::fqbutter(f, q, -2);
        SpecMath::fqcheby(f, q, 1.0f, 0);
        SpecMath::fqcheby(f, q, 1.0f, -2);
        CHECK(f[0] == 42.0f && q[0] == 42.0f);
    }

    // 5. fqbandpass: local bwi per stage & 1st-order stage fc / bwi
    {
        float f4[4] = {}, q4[4] = {}, g4[4] = {};
        SpecMath::fqbessel(f4, q4, 4);
        float f1[2] = {f4[0], 0.0f}, q1[2] = {q4[0], 0.0f}, g1[2] = {};
        SpecMath::fqbandpass(f4, q4, g4, 1000.0f, 200.0f, 2, 0.0f);
        SpecMath::fqbandpass(f1, q1, g1, 1000.0f, 200.0f, 1, 0.0f);
        CHECK(std::fabs(f4[0] - f1[0]) < 1e-5f && std::fabs(f4[1] - f1[1]) < 1e-5f);
        CHECK(std::fabs(q4[0] - q1[0]) < 1e-5f && std::fabs(q4[1] - q1[1]) < 1e-5f);
        CHECK(std::fabs(g4[0] - g1[0]) < 1e-5f && std::fabs(g4[1] - g1[1]) < 1e-5f);

        float f3[4] = {}, q3[4] = {}, g3[4] = {};
        SpecMath::fqbessel(f3, q3, 3);
        float expected_q_1st = 1000.0f / (200.0f * f3[1]);
        SpecMath::fqbandpass(f3, q3, g3, 1000.0f, 200.0f, 2, 0.0f);
        CHECK(std::fabs(q3[2] - expected_q_1st) < 1e-4f);
    }

    // 6. eqzbiquad: fc == 0.0f must not produce NaN
    {
        for (int type : {1, 3, 6, 7}) {
            double a[3] = {}, b[3] = {};
            SpecMath::eqzbiquad(a, b, 0.0f, 1.0f, type, 6.0f);
            for (int k = 0; k < 3; ++k) {
                CHECK(std::isfinite(a[k]) && std::isfinite(b[k]));
            }
        }
    }

    // 7. froot: decreasing function
    {
        auto dec_fn = [](float x, float*, int) -> float { return 1.0f - 3.0f * x; };
        float r = SpecMath::froot(dec_fn, nullptr, 0, 1.0f, 0.0f, 1e-6f);
        CHECK(std::fabs(r - (1.0f / 3.0f)) < 1e-5f);
    }

    // 8. findroot (float* & double*): Cauchy bound & pure-imaginary roots
    {
        float cf_imag[5] = {4.0f, 0.0f, 5.0f, 0.0f, 1.0f};
        double cd_imag[5] = {4.0, 0.0, 5.0, 0.0, 1.0};
        float rf_imag[8] = {}, rd_imag[8] = {};
        CHECK(SpecMath::roots(cf_imag, rf_imag, 4) == 4);
        CHECK(SpecMath::roots(cd_imag, rd_imag, 4) == 4);
        for (const float* r : {rf_imag, rd_imag}) {
            int im1 = 0, im2 = 0;
            for (int i = 0; i < 4; ++i) {
                CHECK(std::fabs(r[2 * i]) < 1e-4f);
                float aim = std::fabs(r[2 * i + 1]);
                if (std::fabs(aim - 1.0f) < 1e-4f) ++im1;
                if (std::fabs(aim - 2.0f) < 1e-4f) ++im2;
            }
            CHECK(im1 == 2 && im2 == 2);
        }

        // Cauchy bound test: (x - 50)(x - 0.1)(x^2 + 1) = x^4 - 50.1x^3 + 6x^2 - 50.1x + 5
        float cf_cb[5] = {5.0f, -50.1f, 6.0f, -50.1f, 1.0f};
        double cd_cb[5] = {5.0, -50.1, 6.0, -50.1, 1.0};
        float rf_cb[8] = {}, rd_cb[8] = {};
        CHECK(SpecMath::roots(cf_cb, rf_cb, 4) == 4);
        CHECK(SpecMath::roots(cd_cb, rd_cb, 4) == 4);
        for (const float* r : {rf_cb, rd_cb}) {
            bool found50 = false;
            for (int i = 0; i < 4; ++i) {
                if (std::fabs(r[2 * i] - 50.0f) < 1e-2f && std::fabs(r[2 * i + 1]) < 1e-2f) {
                    found50 = true;
                }
            }
            CHECK(found50);
        }
    }

    // 9. bessj: negative x symmetry
    {
        CHECK(std::fabs(SpecMath::bessj(-20.0f, 2) - SpecMath::bessj(20.0f, 2)) < 1e-4f);
        CHECK(std::fabs(SpecMath::bessj(-20.0f, 3) + SpecMath::bessj(20.0f, 3)) < 1e-4f);
    }

    std::printf("[PASS] SpecMath Wave 2 regression tests\n");
}

void test_audiosynth() {
    constexpr float kSr = 44100.0f;
    constexpr int kBlock = 256;
    constexpr float kInvBlock = 1.0f / static_cast<float>(kBlock);

    std::vector<int> zero_pmod(kBlock, 0);
    std::vector<float> sine_in(kBlock);
    for (int i = 0; i < kBlock; ++i) {
        sine_in[i] = std::sin(2.0f * kPi * 440.0f * i / kSr);
    }

    // 1. VAOsc (sawtooth: shape=0, and pulse: shape=1)
    VAOsc osc(10000.0f, 20.0f, kSr);
    osc.SetShape(0);
    osc.SetPhase(0.0f);
    std::vector<float> buf(kBlock, 0.0f);
    osc.Update(buf.data(), kBlock, kInvBlock, 0.5f, 0.5f, zero_pmod.data());
    CHECK(all_finite(buf));
    CHECK(rms_energy(buf) > 0.05f);

    osc.SetShape(1);
    osc.SetPhase(0.0f);
    std::vector<float> pulse_buf(kBlock, 0.0f);
    osc.Update(pulse_buf.data(), kBlock, kInvBlock, 0.5f, 0.35f, zero_pmod.data());
    CHECK(all_finite(pulse_buf));
    CHECK(rms_energy(pulse_buf) > 0.05f);

    // 2. WaveOsc
    WaveOsc wosc(64, 2, 10000.0f, 20.0f, kSr);
    std::vector<float> spec(64, 0.0f);
    spec[1] = 1.0f; // 1st harmonic sine
    wosc.LoadTable(spec.data(), 0);
    spec[3] = 0.5f; // add 2nd harmonic
    wosc.LoadTable(spec.data(), 1);
    wosc.SetPhase(0.0f);
    std::vector<float> wout(kBlock, 0.0f);
    wosc.Update(wout.data(), kBlock, kInvBlock, 0.5f, 0.0f, 0.5f, zero_pmod.data());
    CHECK(all_finite(wout));
    CHECK(rms_energy(wout) > 0.1f);

    // 3. FMOsc (modulator + carrier, both add=false and add=true)
    FMOsc fm_mod(10000.0f, 20.0f, kSr);
    FMOsc fm_car(10000.0f, 20.0f, kSr);
    fm_mod.SetPhase(0.0f);
    fm_car.SetPhase(0.0f);
    std::vector<int> pm_sig(kBlock, 0);
    std::vector<float> fm_out(kBlock, 0.0f);
    fm_mod.UpdateMod(pm_sig.data(), kBlock, kInvBlock, 0.5f, 0.5f, 0.1f, zero_pmod.data(), false);
    fm_mod.UpdateMod(pm_sig.data(), kBlock, kInvBlock, 0.5f, 0.5f, 0.1f, zero_pmod.data(), true);
    fm_car.UpdateCar(fm_out.data(), kBlock, kInvBlock, 0.5f, 0.8f, 0.0f, pm_sig.data(), false);
    fm_car.UpdateCar(fm_out.data(), kBlock, kInvBlock, 0.5f, 0.8f, 0.0f, pm_sig.data(), true);
    CHECK(all_finite(fm_out));
    CHECK(rms_energy(fm_out) > 0.05f);

    // 4. RawSawOsc (audio mode + LFO mode)
    RawSawOsc rso(10000.0f, 20.0f, kSr);
    rso.SetPhase(0.0f);
    std::vector<float> rso_out(kBlock, 0.0f);
    rso.Update(rso_out.data(), kBlock, kInvBlock, 0.5f, zero_pmod.data());
    CHECK(all_finite(rso_out));
    CHECK(rms_energy(rso_out) > 0.1f);

    RawSawOsc rso_lfo(10.0f, 0.1f, kSr);
    rso_lfo.SetPhase(0.25f);
    std::vector<float> rso_lfo_out(kBlock, 0.0f);
    rso_lfo.Update(rso_lfo_out.data(), kBlock, kInvBlock, 0.5f, zero_pmod.data());
    CHECK(all_finite(rso_lfo_out));

    // 5. SampleOsc (exercises union { icstdsp_int64 idx; unsigned int idxint[2]; } on ARM64)
    constexpr int kWaveLen = 512;
    std::vector<float> wave(kWaveLen + 16, 0.0f);
    for (int i = 0; i < kWaveLen; ++i) {
        wave[i] = std::sin(2.0f * kPi * 4.0f * i / kWaveLen);
    }
    SampleOsc sosc;
    sosc.PreComp(wave.data(), kWaveLen, 0, kSr);
    std::vector<float> sout(kBlock, 0.0f);
    int status = sosc.Update(sout.data(), wave.data(), kBlock, kInvBlock,
                             1.25f, kWaveLen, 0, 0.0f);
    CHECK(status == 0);
    CHECK(all_finite(sout));
    CHECK(rms_energy(sout) > 0.2f);

    // 6. Noise (white + pink)
    Noise noise;
    std::vector<float> nout(1024, 0.0f);
    noise.SetType(0);
    noise.Update(nout.data(), static_cast<int>(nout.size()));
    CHECK(all_finite(nout));
    CHECK(rms_energy(nout) > 0.3f && rms_energy(nout) < 0.9f);
    noise.SetType(1);
    noise.Update(nout.data(), static_cast<int>(nout.size()));
    CHECK(all_finite(nout));
    CHECK(rms_energy(nout) > 0.1f);

    // 7. RingMod
    RingMod rm(kSr);
    std::vector<float> rm_out(kBlock, 0.0f);
    rm.Update(sine_in.data(), buf.data(), rm_out.data(), kBlock);
    CHECK(all_finite(rm_out));
    CHECK(rms_energy(rm_out) > 0.01f);

    // 8. Delay & VarDelay
    Delay dly(512, kSr);
    dly.SetType(32);
    std::vector<float> dly_out(kBlock, 0.0f);
    dly.Update(sine_in.data(), dly_out.data(), kBlock);
    CHECK(all_finite(dly_out));
    CHECK(rms_energy(dly_out) > 0.1f);

    VarDelay vdly(512.0f);
    std::vector<float> vdly_out(kBlock, 0.0f);
    vdly.Update(sine_in.data(), vdly_out.data(), kBlock, kInvBlock, 24.5f);
    CHECK(all_finite(vdly_out));
    CHECK(rms_energy(vdly_out) > 0.1f);

    // 9. Envelope & Amp
    Envelope env(1000.0f, 1.0f, 8);
    env.Preset(0); // standard ADSR
    env.Event(0);  // keydown
    std::vector<float> env_out(kBlock, 0.0f);
    env.Update(env_out.data(), kBlock);
    CHECK(all_finite(env_out));
    CHECK(rms_energy(env_out) > 0.01f);
    env.Event(1);  // keyup
    env.Update(env_out.data(), kBlock);
    CHECK(all_finite(env_out));

    Amp amp;
    amp.SetType(0);
    std::vector<float> amp_buf = sine_in;
    amp.Update(amp_buf.data(), kBlock, kInvBlock, 0.5f);
    CHECK(all_finite(amp_buf));
    CHECK(rms_energy(amp_buf) > 0.1f);

    // 10. AudioToPM & Hilbert
    AudioToPM a2pm(kSr, 400.0f);
    std::vector<int> pm_out(kBlock, 0);
    a2pm.Update(sine_in.data(), pm_out.data(), kBlock, kInvBlock, 0.5f);
    bool pm_nonzero = false;
    for (int v : pm_out) {
        if (v != 0) { pm_nonzero = true; break; }
    }
    CHECK(pm_nonzero);

    Hilbert hilb;
    std::vector<float> h1(kBlock, 0.0f), h2(kBlock, 0.0f);
    hilb.Update(sine_in.data(), h1.data(), h2.data(), kBlock);
    CHECK(all_finite(h1) && all_finite(h2));
    CHECK(rms_energy(h1) > 0.2f && rms_energy(h2) > 0.2f);

    // 11. Lowpass1, Highpass1, MoogFilter, ChambFilter
    Lowpass1 lp1(kSr, 20.0f);
    std::vector<float> lp1_buf = buf;
    lp1.Update(lp1_buf.data(), kBlock, kInvBlock, 0.5f);
    CHECK(all_finite(lp1_buf) && rms_energy(lp1_buf) > 0.01f);

    Highpass1 hp1(kSr, 20.0f);
    std::vector<float> hp1_buf = buf;
    hp1.Update(hp1_buf.data(), kBlock, kInvBlock, 0.5f);
    CHECK(all_finite(hp1_buf) && rms_energy(hp1_buf) > 0.01f);

    MoogFilter moog(kSr, 20.0f);
    std::vector<float> moog_buf = buf;
    moog.Update(moog_buf.data(), kBlock, kInvBlock, 0.5f, 0.3f);
    CHECK(all_finite(moog_buf));
    CHECK(rms_energy(moog_buf) > 0.01f);

    ChambFilter chamb(kSr, 20.0f);
    chamb.SetType(0); // LP
    std::vector<float> chamb_buf = buf;
    chamb.Update(chamb_buf.data(), kBlock, kInvBlock, 0.5f, 0.2f);
    CHECK(all_finite(chamb_buf));
    CHECK(rms_energy(chamb_buf) > 0.01f);

    std::vector<float> chamb_cmp_buf = buf;
    chamb.UpdateCmp(chamb_cmp_buf.data(), kBlock, kInvBlock, 0.5f, 0.2f);
    CHECK(all_finite(chamb_cmp_buf));
    CHECK(rms_energy(chamb_cmp_buf) > 0.01f);

    std::printf("[PASS] AudioSynth (all 17 classes)\n");
}

void test_audioanalysis() {
    constexpr float kSr = 44100.0f;
    constexpr float kTargetHz = 440.0f;
    constexpr int kSize = 2048;
    std::vector<float> sine(kSize);
    for (int i = 0; i < kSize; ++i) {
        sine[i] = std::sin(2.0f * kPi * kTargetHz * i / kSr);
    }

    // 1. Fundamental frequency detection on a pure sine wave
    for (int type : {2, 3}) {
        cpx res = AudioAnalysis::fundamental(sine.data(), kSize, type);
        float est_hz = res.re * kSr;
        CHECK(std::isfinite(est_hz));
        CHECK(std::fabs(est_hz - kTargetHz) < 1.0f);
        CHECK(res.im > 0.99f);
    }
    for (int type : {0, 1}) {
        cpx res = AudioAnalysis::fundamental(sine.data(), kSize, type);
        CHECK(std::isfinite(res.re) && res.re > 0.0f);
        CHECK(res.im > 0.99f);
    }

    // 2. High-resolution spectral analysis (prespec + spec) + spectralflatness
    constexpr int kSpecN = 512;
    std::vector<float> w(kSpecN + 1), dw(kSpecN + 1), rw(kSpecN + 1);
    float aic[4] = {};
    BlkDsp::hann(w.data(), kSpecN + 1);
    AudioAnalysis::prespec(w.data(), dw.data(), rw.data(), aic, kSpecN);
    std::vector<float> dspec(kSpecN), freq(kSpecN), amp(kSpecN), time(kSpecN), temp(kSpecN);
    for (int i = 0; i < kSpecN; ++i) {
        dspec[i] = std::sin(2.0f * kPi * 1000.0f * i / kSr);
    }
    AudioAnalysis::spec(dspec.data(), freq.data(), amp.data(), time.data(), kSpecN,
                        w.data(), dw.data(), rw.data(), temp.data(), aic);
    int peak_bin = 0;
    float peak_amp = 0.0f;
    for (int i = 0; i < kSpecN / 2; ++i) {
        if (amp[i] > peak_amp) {
            peak_amp = amp[i];
            peak_bin = i;
        }
    }
    CHECK(peak_amp > 0.5f);
    CHECK(std::fabs(freq[peak_bin] * kSr - 1000.0f) < 5.0f);

    std::vector<float> pwr(kSpecN / 2);
    for (int i = 0; i < kSpecN / 2; ++i) {
        pwr[i] = amp[i] * amp[i] + 1e-12f;
    }
    float sf = AudioAnalysis::spectralflatness(pwr.data(), kSpecN / 2, 0.0f, 0.5f);
    CHECK(std::isfinite(sf) && sf >= 0.0f && sf < 0.2f); // tonal signal -> low flatness

    // 3. LPC analysis + direct-form (lpdsynth) and lattice (lplsynth) round-trips
    constexpr int kOrder = 8;
    constexpr int kLpcN = 512;
    std::vector<float> orig(kLpcN);
    for (int i = 0; i < kLpcN; ++i) {
        orig[i] = 0.6f * std::sin(2.0f * kPi * 12.0f * i / kLpcN) +
                  0.3f * std::sin(2.0f * kPi * 31.0f * i / kLpcN);
    }
    std::vector<float> rm(kOrder + 1, 0.0f);
    std::vector<double> a(kOrder + 1, 0.0);
    std::vector<double> k(kOrder, 0.0);
    BlkDsp::bacorr(rm.data(), orig.data(), kOrder + 1, kLpcN);
    cpx durbin = AudioAnalysis::lpdurbin(a.data(), k.data(), rm.data(), kOrder);
    CHECK(durbin.re < 1.0f);

    std::vector<float> resid = orig;
    std::vector<float> c_ana(kOrder, 0.0f);
    AudioAnalysis::lpanalyze(resid.data(), c_ana.data(), a.data(), kLpcN, kOrder);
    CHECK(all_finite(resid));

    std::vector<float> dir_syn = resid;
    std::vector<double> c_dsyn(kOrder, 0.0);
    AudioAnalysis::lpdsynth(dir_syn.data(), c_dsyn.data(), a.data(), kLpcN, kOrder);
    CHECK(all_finite(dir_syn));
    for (int i = 0; i < kLpcN; ++i) {
        CHECK(std::fabs(dir_syn[i] - orig[i]) < 1e-4f);
    }

    std::vector<float> lat_syn = resid;
    std::vector<double> c_lsyn(kOrder, 0.0);
    AudioAnalysis::lplsynth(lat_syn.data(), c_lsyn.data(), k.data(), kLpcN, kOrder);
    CHECK(all_finite(lat_syn));
    for (int i = 0; i < kLpcN; ++i) {
        CHECK(std::fabs(lat_syn[i] - orig[i]) < 1e-4f);
    }

    // 4. Envelope follower, NLMS, zero-crossing counter, transient detector
    std::vector<float> env_r(kSize, 0.0f);
    float env_c = 0.0f;
    AudioAnalysis::envelope(sine.data(), env_r.data(), env_c, kSize, 50.0f, 500.0f, 2);
    CHECK(all_finite(env_r));
    CHECK(env_r.back() > 0.5f && env_r.back() <= 1.05f);

    std::vector<float> x(256), y(256), e(256);
    for (int i = 0; i < 256; ++i) {
        x[i] = std::sin(2.0f * kPi * 7.0f * i / 256.0f);
        y[i] = 0.5f * x[i] + (i > 0 ? 0.25f * x[i - 1] : 0.0f);
    }
    float nlms_h[3] = {}, nlms_c[2] = {};
    AudioAnalysis::nlms(e.data(), x.data(), y.data(), nlms_h, nlms_c, 256, 2, 0.5f);
    CHECK(all_finite(e));
    CHECK(std::fabs(e.back()) < 0.05f);

    float zc_c = 0.0f;
    float zc = AudioAnalysis::zerocross(sine.data(), zc_c, kSize);
    float expected_zc = 2.0f * kTargetHz / kSr;
    CHECK(std::fabs(zc - expected_zc) < 0.002f);

    std::vector<float> tr_in(512, 0.0f), tr_out(512, 0.0f);
    for (int i = 200; i < 512; ++i) {
        tr_in[i] = 0.8f * std::sin(2.0f * kPi * 1000.0f * i / kSr);
    }
    float tr_c[3] = {};
    AudioAnalysis::transamp(tr_in.data(), tr_out.data(), tr_c, 512);
    CHECK(all_finite(tr_out));
    float max_tr = 0.0f;
    for (float v : tr_out) {
        if (v > max_tr) max_tr = v;
    }
    CHECK(max_tr > 1.0f);

    std::printf("[PASS] AudioAnalysis\n");
}

void test_audiofile() {
    const char* tmp_path = "icst_dsp_test_roundtrip.wav";
    constexpr unsigned int kFrames = 256;
    constexpr unsigned int kChannels = 2;
    constexpr unsigned int kRate = 44100;

    AudioFile writer;
    CHECK(writer.Create(kFrames, kChannels, 16, kRate) == 0);
    float* ch0 = writer.GetSafePt(0);
    float* ch1 = writer.GetSafePt(1);
    CHECK(ch0 != nullptr && ch1 != nullptr);
    for (unsigned int i = 0; i < kFrames; ++i) {
        ch0[i] = 0.5f * std::sin(2.0f * kPi * 4.0f * i / kFrames);
        ch1[i] = 0.25f * std::cos(2.0f * kPi * 7.0f * i / kFrames);
    }
    CHECK(writer.SaveWave(tmp_path) == 0);

    AudioFile reader;
    int load_rc = reader.Load(tmp_path);
    std::remove(tmp_path);
    CHECK(load_rc == 0);
    CHECK(reader.GetSize() == kFrames);
    CHECK(reader.GetChannels() == kChannels);
    CHECK(reader.GetRate() == kRate);
    CHECK(reader.GetResolution() == 16);

    float* r0 = reader.GetSafePt(0);
    float* r1 = reader.GetSafePt(1);
    CHECK(r0 != nullptr && r1 != nullptr);
    for (unsigned int i = 0; i < kFrames; ++i) {
        CHECK(std::fabs(r0[i] - ch0[i]) < 1e-3f);
        CHECK(std::fabs(r1[i] - ch1[i]) < 1e-3f);
    }

    std::printf("[PASS] AudioFile\n");
}

void test_audiofile_wave2() {
    // 1. GetSpkPos() definition & speaker flags
    {
        AudioFile af;
        CHECK(af.Create(16, 2, 16, 44100, SPK_FRONT_LEFT | SPK_FRONT_RIGHT) == 0);
        CHECK(af.GetSpkPos() == (SPK_FRONT_LEFT | SPK_FRONT_RIGHT));
    }

    // 2. NULL and empty filename guards
    {
        AudioFile af;
        CHECK(af.Create(8, 1, 16, 44100) == 0);
        CHECK(af.Load(nullptr) == NOFILE);
        CHECK(af.Load("") == NOFILE);
        CHECK(af.LoadRaw(nullptr) == NOFILE);
        CHECK(af.LoadRaw("") == NOFILE);
        CHECK(af.SaveWave(nullptr) == NOFILE);
        CHECK(af.SaveWave("") == NOFILE);
        CHECK(af.AppendWave(nullptr) == NOFILE);
        CHECK(af.AppendWave("") == NOFILE);
    }

    // 3. Create(0, 1) + GetSafePt must not deadlock and must return NULL
    {
        AudioFile empty;
        CHECK(empty.Create(0, 1, 16, 44100) == 0);
        CHECK(empty.GetSafePt(0, true) == nullptr);
        CHECK(empty.Create(16, 1, 16, 44100) == 0);
        CHECK(empty.GetSafePt(5, true) == nullptr);
        CHECK(empty.Create(8, 1, 16, 44100) == 0);
        CHECK(empty.GetSafePt(0, false) != nullptr);
    }

    // 4. LoadRaw: frame offset, 24-bit LE/BE, signed 8-bit, 16-bit/32-bit BE negative samples
    {
        std::string p_raw24_str = make_temp_path("icst_dsp_wave2_raw24.raw");
        const char* p_raw24 = p_raw24_str.c_str();
        {
            std::FILE* f = std::fopen(p_raw24, "wb");
            CHECK(f != nullptr);
            for (int fr = 0; fr < 8; ++fr) {
                int32_t s0 = -(fr + 1) * 0x080000;
                int32_t s1 = (fr + 1) * 0x040000;
                uint32_t u0 = static_cast<uint32_t>(s0);
                uint32_t u1 = static_cast<uint32_t>(s1);
                unsigned char bytes[6] = {
                    static_cast<unsigned char>(u0 & 0xffu),
                    static_cast<unsigned char>((u0 >> 8) & 0xffu),
                    static_cast<unsigned char>((u0 >> 16) & 0xffu),
                    static_cast<unsigned char>(u1 & 0xffu),
                    static_cast<unsigned char>((u1 >> 8) & 0xffu),
                    static_cast<unsigned char>((u1 >> 16) & 0xffu)
                };
                CHECK(std::fwrite(bytes, 1, 6, f) == 6);
            }
            std::fclose(f);
        }
        AudioFile af24;
        int rc24 = af24.LoadRaw(p_raw24, 3, 4, 2, 24, 44100, 0, false, false);
        std::remove(p_raw24);
        CHECK(rc24 == 0);
        CHECK(af24.GetSize() == 4 && af24.GetChannels() == 2);
        float* c0 = af24.GetSafePt(0);
        float* c1 = af24.GetSafePt(1);
        CHECK(c0 != nullptr && c1 != nullptr);
        for (int i = 0; i < 4; ++i) {
            float e0 = -static_cast<float>((3 + i + 1) * 0x080000) / 8388608.0f;
            float e1 = static_cast<float>((3 + i + 1) * 0x040000) / 8388608.0f;
            CHECK(std::fabs(c0[i] - e0) < 1e-6f);
            CHECK(std::fabs(c1[i] - e1) < 1e-6f);
        }

        // 24-bit BE
        std::string p_raw24be_str = make_temp_path("icst_dsp_wave2_raw24be.raw");
        const char* p_raw24be = p_raw24be_str.c_str();
        {
            std::FILE* f = std::fopen(p_raw24be, "wb");
            CHECK(f != nullptr);
            uint32_t u0 = static_cast<uint32_t>(-4194304); // -0.5
            uint32_t u1 = static_cast<uint32_t>(4194304);  // +0.5
            unsigned char bytes[6] = {
                static_cast<unsigned char>((u0 >> 16) & 0xffu),
                static_cast<unsigned char>((u0 >> 8) & 0xffu),
                static_cast<unsigned char>(u0 & 0xffu),
                static_cast<unsigned char>((u1 >> 16) & 0xffu),
                static_cast<unsigned char>((u1 >> 8) & 0xffu),
                static_cast<unsigned char>(u1 & 0xffu)
            };
            CHECK(std::fwrite(bytes, 1, 6, f) == 6);
            std::fclose(f);
        }
        AudioFile af24be;
        int rc24be = af24be.LoadRaw(p_raw24be, 0, 0, 1, 24, 44100, 0, false, true);
        std::remove(p_raw24be);
        CHECK(rc24be == 0 && af24be.GetSize() == 2);
        CHECK(std::fabs(af24be.GetSafePt(0)[0] + 0.5f) < 1e-6f);
        CHECK(std::fabs(af24be.GetSafePt(0)[1] - 0.5f) < 1e-6f);

        // 8-bit signed
        std::string p_raw8s_str = make_temp_path("icst_dsp_wave2_raw8s.raw");
        const char* p_raw8s = p_raw8s_str.c_str();
        {
            std::FILE* f = std::fopen(p_raw8s, "wb");
            CHECK(f != nullptr);
            signed char s8[2] = {-64, 64};
            CHECK(std::fwrite(s8, 1, 2, f) == 2);
            std::fclose(f);
        }
        AudioFile af8s;
        int rc8s = af8s.LoadRaw(p_raw8s, 0, 0, 1, 8, 44100, 0, false, false);
        std::remove(p_raw8s);
        CHECK(rc8s == 0 && af8s.GetSize() == 2);
        CHECK(std::fabs(af8s.GetSafePt(0)[0] + 0.5f) < 1e-6f);
        CHECK(std::fabs(af8s.GetSafePt(0)[1] - 0.5f) < 1e-6f);

        // 16-bit BE & 32-bit BE negative values
        std::string p_raw16be_str = make_temp_path("icst_dsp_wave2_raw16be.raw");
        const char* p_raw16be = p_raw16be_str.c_str();
        {
            std::FILE* f = std::fopen(p_raw16be, "wb");
            CHECK(f != nullptr);
            unsigned char b16[2] = {0xC0, 0x00}; // -16384
            CHECK(std::fwrite(b16, 1, 2, f) == 2);
            std::fclose(f);
        }
        AudioFile af16be;
        int rc16be = af16be.LoadRaw(p_raw16be, 0, 0, 1, 16, 44100, 0, false, true);
        std::remove(p_raw16be);
        CHECK(rc16be == 0 && std::fabs(af16be.GetSafePt(0)[0] + 0.5f) < 1e-5f);

        std::string p_raw32be_str = make_temp_path("icst_dsp_wave2_raw32be.raw");
        const char* p_raw32be = p_raw32be_str.c_str();
        {
            std::FILE* f = std::fopen(p_raw32be, "wb");
            CHECK(f != nullptr);
            unsigned char b32[4] = {0xC0, 0x00, 0x00, 0x00}; // -1073741824
            CHECK(std::fwrite(b32, 1, 4, f) == 4);
            std::fclose(f);
        }
        AudioFile af32be;
        int rc32be = af32be.LoadRaw(p_raw32be, 0, 0, 1, 32, 44100, 0, false, true);
        std::remove(p_raw32be);
        CHECK(rc32be == 0 && std::fabs(af32be.GetSafePt(0)[0] + 0.5f) < 1e-6f);
    }

    // 5. Truncated WAV EOF (GotoChunk), AppendWave without fact, AIFF ReadExtFloat & 24-bit
    {
        std::string p_trunc1_str = make_temp_path("icst_dsp_wave2_trunc1.wav");
        const char* p_trunc1 = p_trunc1_str.c_str();
        {
            std::FILE* f = std::fopen(p_trunc1, "wb");
            CHECK(f != nullptr);
            const unsigned char hdr[12] = {'R','I','F','F', 0x24,0,0,0, 'W','A','V','E'};
            CHECK(std::fwrite(hdr, 1, 12, f) == 12);
            std::fclose(f);
        }
        AudioFile aft1;
        int rct1 = aft1.Load(p_trunc1);
        std::remove(p_trunc1);
        CHECK(rct1 == CORRUPT);

        // WAV with valid fmt chunk followed by zero-length JUNK chunk at EOF (no data chunk)
        std::string p_trunc2_str = make_temp_path("icst_dsp_wave2_trunc2.wav");
        const char* p_trunc2 = p_trunc2_str.c_str();
        {
            std::FILE* f = std::fopen(p_trunc2, "wb");
            CHECK(f != nullptr);
            const unsigned char wav[44] = {
                'R','I','F','F', 36,0,0,0, 'W','A','V','E',
                'f','m','t',' ', 16,0,0,0, 1,0, 1,0, 0x44,0xAC,0,0, 0x88,0x58,1,0, 2,0, 16,0,
                'J','U','N','K', 0,0,0,0
            };
            CHECK(std::fwrite(wav, 1, 44, f) == 44);
            std::fclose(f);
        }
        AudioFile aft2;
        int rct2 = aft2.Load(p_trunc2);
        std::remove(p_trunc2);
        CHECK(rct2 == CORRUPT);

        // AppendWave on WAVE_FORMAT_EXTENSIBLE with missing fact chunk
        std::string p_wex_str = make_temp_path("icst_dsp_wave2_wex_nofact.wav");
        const char* p_wex = p_wex_str.c_str();
        {
            AudioFile wex;
            CHECK(wex.Create(4, 1, 24, 44100) == 0);
            wex.GetSafePt(0)[0] = 0.25f;
            CHECK(wex.SaveWave(p_wex) == 0);
            // Overwrite "fact" tag at byte offset 60 with "junk"
            std::FILE* f = std::fopen(p_wex, "r+b");
            CHECK(f != nullptr);
            CHECK(std::fseek(f, 60, SEEK_SET) == 0);
            const char junk[4] = {'j', 'u', 'n', 'k'};
            CHECK(std::fwrite(junk, 1, 4, f) == 4);
            std::fclose(f);

            int arc = wex.AppendWave(p_wex);
            CHECK(arc == 0);
            AudioFile check_wex;
            int lrc = check_wex.Load(p_wex);
            std::remove(p_wex);
            CHECK(lrc == 0 && check_wex.GetSize() == 8);
        }

        // Valid minimal 24-bit AIFF + crafted AIFF with ex = 0x7fff
        std::string p_aiff_str = make_temp_path("icst_dsp_wave2_test.aiff");
        const char* p_aiff = p_aiff_str.c_str();
        auto write_test_aiff = [&](const char* path, unsigned char ex0, unsigned char ex1) {
            std::FILE* f = std::fopen(path, "wb");
            CHECK(f != nullptr);
            // FORM(12) + COMM(26) + SSND(16 + 6 = 22) -> total after FORM+size = 52
            const unsigned char aiff[60] = {
                'F','O','R','M', 0,0,0,52, 'A','I','F','F',
                'C','O','M','M', 0,0,0,18, 0,1, 0,0,0,2, 0,24,
                ex0,ex1, 0xAC,0x44, 0,0, 0,0, 0,0, // 44100 Hz if ex0=0x40, ex1=0x0E
                'S','S','N','D', 0,0,0,14, 0,0,0,0, 0,0,0,0,
                0xC0,0x00,0x00, // -0.5
                0x40,0x00,0x00  // +0.5
            };
            CHECK(std::fwrite(aiff, 1, 60, f) == 60);
            std::fclose(f);
        };
        write_test_aiff(p_aiff, 0x40, 0x0E);
        AudioFile afa;
        int rca = afa.Load(p_aiff);
        std::remove(p_aiff);
        CHECK(rca == 0 && afa.GetRate() == 44100 && afa.GetSize() == 2);
        CHECK(std::fabs(afa.GetSafePt(0)[0] + 0.5f) < 1e-6f);
        CHECK(std::fabs(afa.GetSafePt(0)[1] - 0.5f) < 1e-6f);

        std::string p_aiff_bad_str = make_temp_path("icst_dsp_wave2_bad.aiff");
        const char* p_aiff_bad = p_aiff_bad_str.c_str();
        write_test_aiff(p_aiff_bad, 0x7F, 0xFF);
        AudioFile afb;
        int rcb = afb.Load(p_aiff_bad);
        std::remove(p_aiff_bad);
        CHECK(rcb == CORRUPT);
    }

    std::printf("[PASS] AudioFile Wave 2 regression tests\n");
}

void test_neuro() {
    // 1. Neurons + Axons (FeedForward + BackPropagate)
    Neurons in_layer(4, NT_LIN);
    Neurons hid_layer(6, NT_SIG);
    Neurons out_layer(2, NT_SIG);
    CHECK(in_layer.GetNofNeurons() == 4);
    CHECK(hid_layer.GetNofNeurons() == 6);
    CHECK(out_layer.GetNofNeurons() == 2);

    Axons ax1(&in_layer, &hid_layer);
    Axons ax2(&hid_layer, &out_layer);
    ax1.Reset(WI_RND);
    ax2.Reset(WI_RND);

    in_layer.n[1] = 0.25f;
    in_layer.n[2] = -0.5f;
    in_layer.n[3] = 0.75f;
    in_layer.n[4] = -0.1f;

    float target[2] = {0.5f, -0.5f};
    for (int iter = 0; iter < 10; ++iter) {
        ax1.FeedForward();
        ax2.FeedForward();
        ax2.BackPropagate(0.1f, target, false);
        ax1.BackPropagate(0.1f, nullptr, true);
    }
    ax1.FeedForward();
    ax2.FeedForward();
    for (int i = 1; i <= 2; ++i) {
        float y = out_layer.n[i];
        CHECK(std::isfinite(y) && y >= -1.0f && y <= 1.0f);
    }

    // 2. Kohonen (Learn + GetNode + GetVector + KMeans)
    Kohonen som(2, 2, 0.2f, 0.01f, 0.0f);
    float c0[2] = {-1.0f, -1.0f};
    float c1[2] = {1.0f, 1.0f};
    for (int i = 0; i < 10; ++i) {
        som.Learn(c0);
        som.Learn(c1);
    }
    int n0 = som.GetNode(c0);
    int n1 = som.GetNode(c1);
    CHECK(n0 >= 0 && n0 < 2 && n1 >= 0 && n1 < 2 && n0 != n1);
    float wvec[2] = {};
    som.GetVector(wvec, n0);
    CHECK(std::isfinite(wvec[0]) && std::isfinite(wvec[1]));

    float km_data[8] = {-1.0f, -1.1f, -0.9f, -1.0f, 1.0f, 1.1f, 0.9f, 1.0f};
    int km_nodes[4] = {};
    int iters = som.KMeans(km_data, 4, km_nodes);
    CHECK(iters >= 0);
    CHECK(km_nodes[0] == km_nodes[1] && km_nodes[2] == km_nodes[3] && km_nodes[0] != km_nodes[2]);

    // 3. PCA (pcomp + decompose + compose round-trip)
    constexpr int kVsize = 3;
    constexpr int kVecs = 8;
    std::vector<float> pdata(kVsize * kVecs);
    for (int v = 0; v < kVecs; ++v) {
        float t = static_cast<float>(v) - 3.5f;
        pdata[v * kVsize + 0] = 2.0f * t;
        pdata[v * kVsize + 1] = 1.0f * t + ((v % 2 == 0) ? 0.1f : -0.1f);
        pdata[v * kVsize + 2] = -0.5f * t;
    }
    std::vector<float> pdata_copy = pdata;
    std::vector<float> pcs(kVsize * 2, 0.0f);
    std::vector<float> mean(kVsize, 0.0f);
    std::vector<float> var(2, 0.0f);
    int ncomp = PCA::pcomp(pcs.data(), mean.data(), var.data(), pdata.data(), kVsize, kVecs, 2);
    CHECK(ncomp == 2);
    CHECK(all_finite(pcs) && all_finite(mean) && all_finite(var));
    CHECK(var[0] > 0.9f); // first component captures dominant variance

    std::vector<float> sample(pdata_copy.begin(), pdata_copy.begin() + kVsize);
    std::vector<float> work = sample;
    float weights[2] = {};
    PCA::decompose(weights, pcs.data(), work.data(), kVsize, 2, mean.data());
    PCA::compose(work.data(), pcs.data(), weights, kVsize, 2, mean.data());
    for (int i = 0; i < kVsize; ++i) {
        CHECK(std::fabs(work[i] - sample[i]) < 1e-4f);
    }

    std::printf("[PASS] Neuro (Neurons, Axons, Kohonen, PCA)\n");
}

void test_audioanalysis_rt_overloads() {
    constexpr float kSr = 44100.0f;
    constexpr int kSize = 1024;
    std::vector<float> sine(kSize);
    for (int i = 0; i < kSize; ++i) {
        sine[i] = 0.7f * std::sin(2.0f * kPi * 440.0f * i / kSr) +
                  0.2f * std::sin(2.0f * kPi * 880.0f * i / kSr);
    }

    // 1. fundamental (types 0..3)
    int fund_ws = AudioAnalysis::fundamental_worksize(kSize);
    CHECK(fund_ws > 0);
    std::vector<float> fund_work(fund_ws, 0.0f);
    for (int type = 0; type <= 3; ++type) {
        cpx ref = AudioAnalysis::fundamental(sine.data(), kSize, type);
        cpx rt = AudioAnalysis::fundamental(sine.data(), kSize, type, fund_work.data());
        CHECK(std::fabs(ref.re - rt.re) < 1e-7f);
        CHECK(std::fabs(ref.im - rt.im) < 1e-7f);
    }

    // 2. lpanalyze, gliding lplsynth, lpctolsf, static & gliding lpssynth
    constexpr int kOrder = 8;
    constexpr int kLpcN = 256;
    std::vector<float> orig(kLpcN);
    for (int i = 0; i < kLpcN; ++i) {
        orig[i] = 0.6f * std::sin(2.0f * kPi * 7.0f * i / kLpcN) +
                  0.3f * std::sin(2.0f * kPi * 19.0f * i / kLpcN);
    }
    std::vector<float> rm(kOrder + 1, 0.0f);
    std::vector<double> a(kOrder + 1, 0.0), k(kOrder, 0.0);
    BlkDsp::bacorr(rm.data(), orig.data(), kOrder + 1, kLpcN);
    AudioAnalysis::lpdurbin(a.data(), k.data(), rm.data(), kOrder);

    std::vector<float> resid_ref = orig, resid_rt = orig;
    std::vector<float> c_ana_ref(kOrder, 0.0f), c_ana_rt(kOrder, 0.0f);
    std::vector<float> lpana_work(AudioAnalysis::lpanalyze_worksize(kOrder), 0.0f);
    AudioAnalysis::lpanalyze(resid_ref.data(), c_ana_ref.data(), a.data(), kLpcN, kOrder);
    AudioAnalysis::lpanalyze(resid_rt.data(), c_ana_rt.data(), a.data(), kLpcN, kOrder, lpana_work.data());
    for (int i = 0; i < kLpcN; ++i) {
        CHECK(std::fabs(resid_ref[i] - resid_rt[i]) < 1e-6f);
    }

    std::vector<double> k2(kOrder);
    for (int i = 0; i < kOrder; ++i) {
        k2[i] = 0.8 * k[i];
    }
    std::vector<float> lpl_ref = resid_ref, lpl_rt = resid_rt;
    std::vector<double> c_lpl_ref(kOrder, 0.0), c_lpl_rt(kOrder, 0.0);
    std::vector<double> lpl_work(AudioAnalysis::lplsynth_worksize(kOrder), 0.0);
    AudioAnalysis::lplsynth(lpl_ref.data(), c_lpl_ref.data(), k.data(), k2.data(), kLpcN, kOrder);
    AudioAnalysis::lplsynth(lpl_rt.data(), c_lpl_rt.data(), k.data(), k2.data(), kLpcN, kOrder, lpl_work.data());
    for (int i = 0; i < kLpcN; ++i) {
        CHECK(std::fabs(lpl_ref[i] - lpl_rt[i]) < 1e-6f);
    }

    // lpctolsf
    std::vector<float> lsf_ref(kOrder, 0.0f), lsf_rt(kOrder, 0.0f);
    std::vector<float> lsf_work(AudioAnalysis::lpctolsf_worksize(kOrder, 1024), 0.0f);
    bool ok_ref = AudioAnalysis::lpctolsf(lsf_ref.data(), a.data(), kOrder, 1024);
    bool ok_rt = AudioAnalysis::lpctolsf(lsf_rt.data(), a.data(), kOrder, 1024, lsf_work.data());
    CHECK(ok_ref && ok_rt);
    for (int i = 0; i < kOrder; ++i) {
        CHECK(std::fabs(lsf_ref[i] - lsf_rt[i]) < 1e-7f);
    }

    // static & gliding lpssynth (including size == 1 path)
    std::vector<double> lps_work(AudioAnalysis::lpssynth_worksize(kOrder), 0.0);
    std::vector<float> lps_s_ref = resid_ref, lps_s_rt = resid_rt;
    std::vector<double> c_lpss_ref(2 * kOrder + 1, 0.0), c_lpss_rt(2 * kOrder + 1, 0.0);
    AudioAnalysis::lpssynth(lps_s_ref.data(), lsf_ref.data(), c_lpss_ref.data(), kLpcN, kOrder);
    AudioAnalysis::lpssynth(lps_s_rt.data(), lsf_rt.data(), c_lpss_rt.data(), kLpcN, kOrder, lps_work.data());
    CHECK(all_finite(lps_s_rt));
    for (int i = 0; i < kLpcN; ++i) {
        CHECK(std::fabs(lps_s_ref[i] - lps_s_rt[i]) < 1e-6f);
    }

    std::vector<float> lsf_end = lsf_ref;
    for (float& f : lsf_end) {
        f = std::min(0.49f, f * 1.05f);
    }
    std::vector<float> lps_g_ref = resid_ref, lps_g_rt = resid_rt;
    std::vector<double> c_lpsg_ref(2 * kOrder + 1, 0.0), c_lpsg_rt(2 * kOrder + 1, 0.0);
    AudioAnalysis::lpssynth(lps_g_ref.data(), lsf_ref.data(), lsf_end.data(), c_lpsg_ref.data(), kLpcN, kOrder);
    AudioAnalysis::lpssynth(lps_g_rt.data(), lsf_ref.data(), lsf_end.data(), c_lpsg_rt.data(), kLpcN, kOrder, lps_work.data());
    CHECK(all_finite(lps_g_rt));
    for (int i = 0; i < kLpcN; ++i) {
        CHECK(std::fabs(lps_g_ref[i] - lps_g_rt[i]) < 1e-5f);
    }
    float s1_ref = resid_ref[0], s1_rt = resid_rt[0];
    AudioAnalysis::lpssynth(&s1_ref, lsf_ref.data(), lsf_end.data(), c_lpsg_ref.data(), 1, kOrder);
    AudioAnalysis::lpssynth(&s1_rt, lsf_ref.data(), lsf_end.data(), c_lpsg_rt.data(), 1, kOrder, lps_work.data());
    CHECK(std::fabs(s1_ref - s1_rt) < 1e-6f);

    // 3. mqtracks
    constexpr int kSpecN = 128;
    std::vector<float> freq(kSpecN, 0.0f), amp(kSpecN, 0.0f);
    freq[10] = 0.08f; amp[10] = 0.8f;
    freq[25] = 0.20f; amp[25] = 0.4f;
    std::vector<float> c_mq_ref(kSpecN + 1, 0.0f), c_mq_rt(kSpecN + 1, 0.0f);
    std::vector<int> idx_ref(kSpecN / 2, 0), link_ref(kSpecN / 2, 0);
    std::vector<int> idx_rt(kSpecN / 2, 0), link_rt(kSpecN / 2, 0);
    std::vector<int> mq_work(AudioAnalysis::mqtracks_worksize(kSpecN), 0);
    int trk_ref = 0, trk_rt = 0;
    AudioAnalysis::mqtracks(idx_ref.data(), link_ref.data(), trk_ref, freq.data(), amp.data(), c_mq_ref.data(), kSpecN);
    AudioAnalysis::mqtracks(idx_rt.data(), link_rt.data(), trk_rt, freq.data(), amp.data(), c_mq_rt.data(), kSpecN, mq_work.data());
    CHECK(trk_ref == trk_rt && trk_ref == 2);
    for (int i = 0; i < trk_ref; ++i) {
        CHECK(idx_ref[i] == idx_rt[i] && link_ref[i] == link_rt[i]);
    }

    // 4. spectomfcc
    constexpr int kMfccBins = 128;
    constexpr int kBands = 23;
    constexpr int kCofs = 13;
    std::vector<float> pspec(kMfccBins + 1, 0.01f);
    pspec[12] = 2.5f;
    pspec[30] = 1.2f;
    std::vector<float> mfcc_ref(kCofs, 0.0f), mfcc_rt(kCofs, 0.0f);
    std::vector<int> mfcc_iw(AudioAnalysis::spectomfcc_iworksize(kBands), 0);
    std::vector<float> mfcc_fw(AudioAnalysis::spectomfcc_fworksize(kBands), 0.0f);
    AudioAnalysis::spectomfcc(pspec.data(), mfcc_ref.data(), kMfccBins, kBands, kCofs, kSr, 8000.0f, 64.0f);
    AudioAnalysis::spectomfcc(pspec.data(), mfcc_rt.data(), kMfccBins, kBands, kCofs, kSr, 8000.0f, 64.0f, mfcc_iw.data(), mfcc_fw.data());
    for (int i = 0; i < kCofs; ++i) {
        CHECK(std::fabs(mfcc_ref[i] - mfcc_rt[i]) < 1e-6f);
    }

    // 5. matchingpursuit
    constexpr int kMpSize = 16;
    constexpr int kAtoms = 4;
    std::vector<float> dict(kAtoms * kMpSize, 0.0f);
    for (int a_idx = 0; a_idx < kAtoms; ++a_idx) {
        dict[a_idx * kMpSize + a_idx * 2] = 1.0f;
    }
    std::vector<float> mp_ref(kMpSize, 0.0f), mp_rt(kMpSize, 0.0f);
    mp_ref[2] = mp_rt[2] = 0.75f;
    mp_ref[4] = mp_rt[4] = -0.5f;
    std::vector<float> w_ref(2, 0.0f), w_rt(2, 0.0f);
    std::vector<int> id_ref(2, 0), id_rt(2, 0);
    std::vector<float> mp_work(AudioAnalysis::matchingpursuit_worksize(kAtoms), 0.0f);
    AudioAnalysis::matchingpursuit(w_ref.data(), id_ref.data(), 2, dict.data(), kAtoms, mp_ref.data(), kMpSize);
    AudioAnalysis::matchingpursuit(w_rt.data(), id_rt.data(), 2, dict.data(), kAtoms, mp_rt.data(), kMpSize, mp_work.data());
    for (int i = 0; i < 2; ++i) {
        CHECK(id_ref[i] == id_rt[i] && std::fabs(w_ref[i] - w_rt[i]) < 1e-6f);
    }

    std::printf("[PASS] AudioAnalysis RT-safe overloads\n");
}

void test_degenerate_inputs() {
    constexpr float kSr = 44100.0f;

    // 1. AudioAnalysis::fundamental on all-zero, DC-only, and tiny buffers (all 4 types)
    for (int sz : {1, 2, 4, 64, 256}) {
        std::vector<float> zeros(sz, 0.0f);
        std::vector<float> dc(sz, 0.5f);
        int ws = AudioAnalysis::fundamental_worksize(sz);
        std::vector<float> work(std::max(1, ws), 0.0f);
        for (int type = 0; type <= 3; ++type) {
            cpx rz = AudioAnalysis::fundamental(zeros.data(), sz, type);
            cpx rdc = AudioAnalysis::fundamental(dc.data(), sz, type);
            cpx rzw = AudioAnalysis::fundamental(zeros.data(), sz, type, work.data());
            cpx rdcw = AudioAnalysis::fundamental(dc.data(), sz, type, work.data());
            CHECK(std::isfinite(rz.re) && std::isfinite(rz.im));
            CHECK(std::isfinite(rdc.re) && std::isfinite(rdc.im));
            CHECK(rz.re == 0.0f && rz.im == 0.0f);
            CHECK(rdc.re == 0.0f && rdc.im == 0.0f);
            CHECK(rzw.re == 0.0f && rzw.im == 0.0f);
            CHECK(rdcw.re == 0.0f && rdcw.im == 0.0f);
        }
    }

    // 2. AudioAnalysis routines with all-zero / DC / minimal sizes & orders
    for (int ord : {1, 2}) {
        std::vector<float> rm(ord + 1, 0.0f);
        std::vector<double> a(ord + 1, 0.0), k(ord, 0.0);
        cpx dur = AudioAnalysis::lpdurbin(a.data(), k.data(), rm.data(), ord);
        CHECK(std::isfinite(dur.re) && std::isfinite(dur.im));

        std::vector<float> zbuf(4, 0.0f);
        std::vector<float> dcbuf(4, 0.25f);
        std::vector<float> c_ana(ord, 0.0f);
        std::vector<float> lp_w(AudioAnalysis::lpanalyze_worksize(ord), 0.0f);
        AudioAnalysis::lpanalyze(zbuf.data(), c_ana.data(), a.data(), 4, ord, lp_w.data());
        AudioAnalysis::lpanalyze(dcbuf.data(), c_ana.data(), a.data(), 1, ord, lp_w.data());
        CHECK(all_finite(zbuf) && all_finite(dcbuf));

        std::vector<double> c_lpl(ord, 0.0);
        std::vector<double> lpl_w(AudioAnalysis::lplsynth_worksize(ord), 0.0);
        AudioAnalysis::lplsynth(zbuf.data(), c_lpl.data(), k.data(), k.data(), 1, ord, lpl_w.data());
        AudioAnalysis::lplsynth(dcbuf.data(), c_lpl.data(), k.data(), k.data(), 4, ord, lpl_w.data());
        CHECK(all_finite(zbuf) && all_finite(dcbuf));
    }

    // Minimal even order=2 for lpctolsf & lpssynth
    {
        double a2[3] = {1.0, 0.0, 0.0};
        float lsf2[2] = {0.1f, 0.3f};
        std::vector<float> lsf_w(AudioAnalysis::lpctolsf_worksize(2, 32), 0.0f);
        (void)AudioAnalysis::lpctolsf(lsf2, a2, 2, 32, lsf_w.data());
        std::vector<double> c_lps(5, 0.0);
        std::vector<double> lps_w(AudioAnalysis::lpssynth_worksize(2), 0.0);
        float z4[4] = {};
        AudioAnalysis::lpssynth(z4, lsf2, c_lps.data(), 4, 2, lps_w.data());
        AudioAnalysis::lpssynth(z4, lsf2, lsf2, c_lps.data(), 1, 2, lps_w.data());
        AudioAnalysis::lpssynth(z4, lsf2, lsf2, c_lps.data(), 4, 2, lps_w.data());
        for (float v : z4) { CHECK(std::isfinite(v)); }
    }

    // Zero/minimal spec, mqtracks, nlms, transamp, spectomfcc, matchingpursuit
    {
        constexpr int kSpecN = 8;
        std::vector<float> w(kSpecN + 1), dw(kSpecN + 1), rw(kSpecN + 1), temp(kSpecN);
        float aic[4] = {};
        BlkDsp::hann(w.data(), kSpecN + 1);
        AudioAnalysis::prespec(w.data(), dw.data(), rw.data(), aic, kSpecN);
        std::vector<float> zd(kSpecN, 0.0f), freq(kSpecN, 0.0f), amp(kSpecN, 0.0f), tm(kSpecN, 0.0f);
        AudioAnalysis::spec(zd.data(), freq.data(), amp.data(), tm.data(), kSpecN, w.data(), dw.data(), rw.data(), temp.data(), aic);
        CHECK(all_finite(zd) && all_finite(freq) && all_finite(amp) && all_finite(tm));

        std::vector<float> c_mq(kSpecN + 1, 0.0f);
        std::vector<int> idx(kSpecN / 2, 0), lnk(kSpecN / 2, 0), mq_w(AudioAnalysis::mqtracks_worksize(kSpecN), 0);
        int trk = 0;
        AudioAnalysis::mqtracks(idx.data(), lnk.data(), trk, freq.data(), amp.data(), c_mq.data(), kSpecN, mq_w.data());
        CHECK(trk == 0);

        float x1[1] = {0.0f}, y1[1] = {0.0f}, e1[1] = {0.0f}, h2[2] = {}, c1[1] = {}, r1[1] = {}, tc[3] = {};
        AudioAnalysis::nlms(e1, x1, y1, h2, c1, 1, 1, 0.5f);
        AudioAnalysis::transamp(x1, r1, tc, 1);
        CHECK(std::isfinite(e1[0]) && std::isfinite(r1[0]));

        std::vector<float> zspec(17, 0.0f), mfcc(4, 0.0f), mf_fw(AudioAnalysis::spectomfcc_fworksize(4), 0.0f);
        std::vector<int> mf_iw(AudioAnalysis::spectomfcc_iworksize(4), 0);
        AudioAnalysis::spectomfcc(zspec.data(), mfcc.data(), 16, 4, 4, kSr, 8000.0f, 64.0f, mf_iw.data(), mf_fw.data());
        CHECK(all_finite(mfcc));

        std::vector<float> zdata(4, 0.0f), dict(4, 0.0f), mp_w(AudioAnalysis::matchingpursuit_worksize(1), 0.0f);
        float w1[1] = {}; int id1[1] = {};
        AudioAnalysis::matchingpursuit(w1, id1, 1, dict.data(), 1, zdata.data(), 4, mp_w.data());
        CHECK(std::isfinite(w1[0]) && all_finite(zdata));
    }

    // 3. AudioSynth classes with all-zero/DC buffers and minimal block size = 1
    {
        float z1 = 0.0f, dc1 = 0.5f;
        int pmod1 = 0;

        ChambFilter cf(kSr, 20.0f);
        cf.SetType(0);
        cf.Update(&z1, 1, 1.0f, 0.5f, 0.5f);
        cf.UpdateCmp(&dc1, 1, 1.0f, 0.0f, 0.0f);
        CHECK(std::isfinite(z1) && std::isfinite(dc1));

        MoogFilter mf(kSr, 20.0f);
        mf.Update(&z1, 1, 1.0f, 0.0f, 0.0f);
        mf.Update(&dc1, 1, 1.0f, 1.0f, 1.0f);
        CHECK(std::isfinite(z1) && std::isfinite(dc1));

        Lowpass1 lp1(kSr, 20.0f);
        Highpass1 hp1(kSr, 20.0f);
        lp1.Update(&z1, 1, 1.0f, 0.0f);
        hp1.Update(&dc1, 1, 1.0f, 1.0f);
        CHECK(std::isfinite(z1) && std::isfinite(dc1));

        VAOsc va(10000.0f, 20.0f, kSr);
        va.Update(&z1, 1, 1.0f, 0.5f, 0.5f, &pmod1);
        CHECK(std::isfinite(z1));

        WaveOsc wo(8, 2, 10000.0f, 20.0f, kSr);
        float zspec[8] = {};
        wo.LoadTable(zspec, 0);
        wo.Update(&z1, 1, 1.0f, 0.5f, 0.0f, 0.0f, &pmod1);
        CHECK(std::isfinite(z1));

        FMOsc fm(10000.0f, 20.0f, kSr);
        int pm1 = 0;
        fm.UpdateMod(&pm1, 1, 1.0f, 0.5f, 0.0f, 0.0f, &pmod1);
        fm.UpdateCar(&z1, 1, 1.0f, 0.5f, 0.0f, 0.0f, &pm1);
        CHECK(std::isfinite(z1));

        Hilbert hilb;
        float h1 = 0.0f, h2 = 0.0f;
        hilb.Update(&z1, &h1, &h2, 1);
        CHECK(std::isfinite(h1) && std::isfinite(h2));

        RingMod rm(kSr);
        float rmo = 0.0f;
        rm.Update(&z1, &dc1, &rmo, 1);
        CHECK(std::isfinite(rmo));

        Delay dly(4, kSr);
        float dlyo = 0.0f;
        dly.SetType(1);
        dly.Update(&z1, &dlyo, 1);
        CHECK(std::isfinite(dlyo));

        VarDelay vdly(4.0f);
        float vdlyo = 0.0f;
        vdly.Update(&dc1, &vdlyo, 1, 1.0f, 1.5f);
        CHECK(std::isfinite(vdlyo));

        SampleOsc sosc;
        float sbuf[32] = {};
        sosc.PreComp(sbuf, 16, 0, kSr);
        float so = 0.0f;
        (void)sosc.Update(&so, sbuf, 1, 1.0f, 1.0f, 16, 0, 0.0f);
        CHECK(std::isfinite(so));

        Envelope env(100.0f, 1.0f, 4);
        env.Preset(0);
        float eo = 0.0f;
        env.Update(&eo, 1);
        CHECK(std::isfinite(eo));
    }

    std::printf("[PASS] Degenerate inputs (zeros, DC, minimal sizes/orders)\n");
}

void test_audiosynth_wave1() {
    constexpr float kSr = 44100.0f;

    // 1. ChambFilter empirical block-size invariance & LP frequency response check (mode 0)
    {
        auto run_invariance = [&](bool use_cmp, const char* label) {
            ChambFilter f128(kSr, 20.0f), f64(kSr, 20.0f), f1(kSr, 20.0f);
            f128.SetType(0);
            f64.SetType(0);
            f1.SetType(0);

            // Prime all 3 identically so fc and d converge to target (freq=0.5, res=0.2)
            std::vector<float> prime(64, 0.0f);
            for (int blk = 0; blk < 2; ++blk) {
                if (use_cmp) {
                    f128.UpdateCmp(prime.data(), 64, 1.0f / 64.0f, 0.5f, 0.2f);
                    std::fill(prime.begin(), prime.end(), 0.0f);
                    f64.UpdateCmp(prime.data(), 64, 1.0f / 64.0f, 0.5f, 0.2f);
                    std::fill(prime.begin(), prime.end(), 0.0f);
                    f1.UpdateCmp(prime.data(), 64, 1.0f / 64.0f, 0.5f, 0.2f);
                    std::fill(prime.begin(), prime.end(), 0.0f);
                } else {
                    f128.Update(prime.data(), 64, 1.0f / 64.0f, 0.5f, 0.2f);
                    std::fill(prime.begin(), prime.end(), 0.0f);
                    f64.Update(prime.data(), 64, 1.0f / 64.0f, 0.5f, 0.2f);
                    std::fill(prime.begin(), prime.end(), 0.0f);
                    f1.Update(prime.data(), 64, 1.0f / 64.0f, 0.5f, 0.2f);
                    std::fill(prime.begin(), prime.end(), 0.0f);
                }
            }

            std::vector<float> sig(128);
            for (int i = 0; i < 128; ++i) {
                sig[i] = 0.4f * std::sin(2.0f * kPi * 300.0f * i / kSr) +
                         0.3f * std::sin(2.0f * kPi * 2000.0f * i / kSr) +
                         0.2f * std::sin(2.0f * kPi * 8000.0f * i / kSr);
            }
            std::vector<float> out128 = sig, out64 = sig, out1 = sig;

            if (use_cmp) {
                f128.UpdateCmp(out128.data(), 128, 1.0f / 128.0f, 0.5f, 0.2f);
                for (int b = 0; b < 2; ++b) {
                    f64.UpdateCmp(out64.data() + b * 64, 64, 1.0f / 64.0f, 0.5f, 0.2f);
                }
                for (int s = 0; s < 128; ++s) {
                    f1.UpdateCmp(out1.data() + s, 1, 1.0f, 0.5f, 0.2f);
                }
            } else {
                f128.Update(out128.data(), 128, 1.0f / 128.0f, 0.5f, 0.2f);
                for (int b = 0; b < 2; ++b) {
                    f64.Update(out64.data() + b * 64, 64, 1.0f / 64.0f, 0.5f, 0.2f);
                }
                for (int s = 0; s < 128; ++s) {
                    f1.Update(out1.data() + s, 1, 1.0f, 0.5f, 0.2f);
                }
            }

            float diff_128_64 = 0.0f, diff_128_1 = 0.0f;
            for (int i = 0; i < 128; ++i) {
                diff_128_64 = std::max(diff_128_64, std::fabs(out128[i] - out64[i]));
                diff_128_1 = std::max(diff_128_1, std::fabs(out128[i] - out1[i]));
            }

            // Measure LP frequency response at (freq=0.5, res=0.0)
            auto measure_rms = [&](float freq_hz) {
                ChambFilter flp(kSr, 20.0f);
                flp.SetType(0);
                std::vector<float> z(128, 0.0f);
                if (use_cmp) { flp.UpdateCmp(z.data(), 128, 1.0f / 128.0f, 0.5f, 0.0f); }
                else         { flp.Update(z.data(), 128, 1.0f / 128.0f, 0.5f, 0.0f); }
                std::vector<float> x(1024);
                for (int i = 0; i < 1024; ++i) {
                    x[i] = 0.5f * std::sin(2.0f * kPi * freq_hz * i / kSr);
                }
                if (use_cmp) { flp.UpdateCmp(x.data(), 1024, 1.0f / 1024.0f, 0.5f, 0.0f); }
                else         { flp.Update(x.data(), 1024, 1.0f / 1024.0f, 0.5f, 0.0f); }
                std::vector<float> tail(x.begin() + 512, x.end());
                return rms_energy(tail);
            };
            float rms_lo = measure_rms(150.0f);
            float rms_hi = measure_rms(15000.0f);

            ChambFilter fdc(kSr, 20.0f);
            fdc.SetType(0);
            std::vector<float> dc(1024, 1.0f);
            if (use_cmp) { fdc.UpdateCmp(dc.data(), 1024, 1.0f / 1024.0f, 0.5f, 0.0f); }
            else         { fdc.Update(dc.data(), 1024, 1.0f / 1024.0f, 0.5f, 0.0f); }

            std::printf("  [ChambFilter %s] diff(128 vs 64)=%.6g, diff(128 vs 1)=%.6g, "
                        "rms_lo(150Hz)=%.6f, rms_hi(15kHz)=%.6f, dc=%.6f\n",
                        label, diff_128_64, diff_128_1, rms_lo, rms_hi, dc.back());
            std::fflush(stdout);

            return (diff_128_64 < 1e-4f) &&
                   (diff_128_1 < 1e-4f) &&
                   (rms_lo > (use_cmp ? 0.1f : 0.25f)) &&
                   (rms_hi < 0.05f * rms_lo) &&
                   (std::fabs(dc.back() - (use_cmp ? 0.5f : 1.0f)) < 0.05f);
        };
        bool ok_lin = run_invariance(false, "Update");
        bool ok_cmp = run_invariance(true, "UpdateCmp");
        CHECK(ok_lin && ok_cmp);
    }

    // 2. Envelope: ctor init, values <= 0 guard, maxsegs >= 4 for ABDSR, SetSegment type 5 startlevel
    {
        Envelope env_fresh(100.0f, 1.0f, 4);
        std::vector<float> out(16, 1.0f);
        env_fresh.Update(out.data(), 16);
        CHECK(all_finite(out));
        for (float v : out) {
            CHECK(v == 0.0f);
        }
        env_fresh.Update(nullptr, 0);
        env_fresh.Update(nullptr, -4);

        // ABDSR with maxsegs=3 requested (must clamp to >= 4 so segment 3 works)
        Envelope abdsr(1000.0f, 1.0f, 3);
        abdsr.Preset(ENVELOPE_P_ABDSR);
        abdsr.SetParam(ENVELOPE_TIME, 0.0f, 0);
        abdsr.SetParam(ENVELOPE_LEVEL, 1.0f, 0);
        abdsr.SetParam(ENVELOPE_TIME, 0.0f, 1);
        abdsr.SetParam(ENVELOPE_LEVEL, 0.8f, 1);
        abdsr.SetParam(ENVELOPE_TIME, 0.2f, 2);
        abdsr.SetParam(ENVELOPE_LEVEL, 0.6f, 2);
        abdsr.SetParam(ENVELOPE_TIME, 0.8f, 3);
        abdsr.SetParam(ENVELOPE_LEVEL, 0.0f, 3);
        abdsr.Event(0);
        std::vector<float> segbuf(64, 0.0f);
        abdsr.Update(segbuf.data(), 64);
        abdsr.Event(1);
        abdsr.Update(segbuf.data(), 16);
        CHECK(segbuf[0] > 0.4f && segbuf[15] > 0.4f);

        // SetSegment type 5: check fabsf(startlevel) instead of stale fabs(x)
        Envelope env5(100000.0f, 1.0f, 4);
        env5.SetParam(ENVELOPE_STYPE, ENVELOPE_ST_CLASSICATTACK, 0);
        env5.SetParam(ENVELOPE_TIME, 0.0f, 0);
        env5.SetParam(ENVELOPE_LEVEL, 0.8f, 0);
        env5.SetParam(ENVELOPE_NEXTS, 1.0f, 0);
        env5.SetParam(ENVELOPE_STYPE, ENVELOPE_ST_CONCAVE, 1);
        env5.SetParam(ENVELOPE_TIME, 1.0f, 1);
        env5.SetParam(ENVELOPE_LEVEL, 1.0f, 1);
        env5.SetParam(ENVELOPE_NEXTS, 2.0f, 1);
        env5.SetParam(ENVELOPE_STYPE, ENVELOPE_ST_INFINITEEXP, 2);
        env5.SetParam(ENVELOPE_TIME, 0.5f, 2);
        env5.SetParam(ENVELOPE_LEVEL, 0.0f, 2);
        env5.SetParam(ENVELOPE_NEXTS, 2.0f, 2);
        env5.SetParam(ENVELOPE_RELSEG, 2.0f);
        env5.Event(0);
        float two[2] = {};
        env5.Update(two, 2);
        env5.Event(1);
        std::vector<float> rel(16, 0.0f);
        env5.Update(rel.data(), 16);
        CHECK(rel[0] > 0.7f);
    }

    // 3. WaveOsc: maxpitch == minpitch, samples <= 0, wave glide bounds, SetPhase UB & SPSC
    {
        WaveOsc wo_eq(64, 2, 440.0f, 440.0f, kSr);
        std::vector<float> spec(64, 0.0f);
        spec[1] = 1.0f;
        wo_eq.LoadTable(spec.data(), 0);
        wo_eq.LoadTable(spec.data(), 1);
        std::vector<int> pmod(64, 0);
        std::vector<float> out(64, 0.0f);
        wo_eq.Update(out.data(), 64, 1.0f / 64.0f, 0.5f, 0.0f, 0.5f, pmod.data());
        CHECK(all_finite(out) && rms_energy(out) > 0.1f);
        wo_eq.Update(nullptr, 0, 0.0f, 0.5f, 0.0f, 0.0f, nullptr);
        wo_eq.Update(nullptr, -2, 0.0f, 0.5f, 0.0f, 0.0f, nullptr);

        WaveOsc wo_glide(32, 4, 4000.0f, 100.0f, kSr);
        std::vector<float> spec32(32, 0.0f);
        spec32[1] = 1.0f;
        for (int t = 0; t < 4; ++t) {
            wo_glide.LoadTable(spec32.data(), t);
        }
        std::vector<float> g3(3, 0.0f);
        wo_glide.Update(g3.data(), 3, 1.0f / 3.0f, 0.5f, 0.0f, 1.0f, pmod.data());
        CHECK(all_finite(g3));
        wo_glide.Update(g3.data(), 3, 1.0f, 0.5f, 0.0f, 0.0f, pmod.data());
        CHECK(all_finite(g3));
    }

    // 4. VarDelay: samples <= 0, delay non-negative clamp
    {
        VarDelay vd(16.0f);
        vd.Update(nullptr, nullptr, 0, 0.0f, 1.0f);
        vd.Update(nullptr, nullptr, -2, 0.0f, 1.0f);

        std::vector<float> fill_in(16, 10.0f), fill_out(16, 0.0f);
        vd.Update(fill_in.data(), fill_out.data(), 16, 1.0f / 16.0f, 10.0f);

        std::vector<float> z_in(4, 0.0f), z_out(4, 0.0f);
        vd.Update(z_in.data(), z_out.data(), 3, 1.0f, 0.0f);
        CHECK(all_finite(z_out));
        vd.Update(z_in.data(), z_out.data(), 4, 0.25f, 0.0f);
        CHECK(all_finite(z_out));
        for (float v : z_out) {
            CHECK(std::fabs(v) < 5.0f);
        }
    }

    // 5. RawSawOsc: LFO threshold & int32 overflow + SetPhase UB across all 4 oscs
    {
        RawSawOsc rso_mid(0.003f * kSr, 1.0f, kSr);
        std::vector<int> pmod(64, 0);
        std::vector<float> out(64, 0.0f);
        rso_mid.SetPhase(0.75f);
        rso_mid.SetPhase(1.0f);
        rso_mid.Update(out.data(), 64, 1.0f / 64.0f, 1.0f, pmod.data());
        CHECK(all_finite(out));

        RawSawOsc rso_lfo(0.0019f * kSr, 0.01f, kSr);
        rso_lfo.SetPhase(0.75f);
        rso_lfo.Update(out.data(), 64, 1.0f / 64.0f, 1.0f, pmod.data());
        CHECK(all_finite(out));

        WaveOsc wo(32, 2, 4000.0f, 20.0f, kSr);
        std::vector<float> spec32(32, 0.0f);
        spec32[1] = 1.0f;
        wo.LoadTable(spec32.data(), 0);
        wo.LoadTable(spec32.data(), 1);
        wo.SetPhase(0.25f);
        wo.SetPhase(0.75f);
        wo.SetPhase(1.0f);
        wo.Update(out.data(), 64, 1.0f / 64.0f, 0.5f, 0.0f, 0.0f, pmod.data());
        CHECK(all_finite(out));

        FMOsc fm(4000.0f, 20.0f, kSr);
        fm.SetPhase(0.25f);
        fm.SetPhase(0.75f);
        fm.SetPhase(1.0f);
        fm.UpdateCar(out.data(), 64, 1.0f / 64.0f, 0.5f, 0.5f, 0.0f, pmod.data());
        CHECK(all_finite(out));

        VAOsc va(4000.0f, 20.0f, kSr);
        va.SetPhase(0.25f);
        va.SetPhase(0.75f);
        va.SetPhase(1.0f);
        va.Update(out.data(), 64, 1.0f / 64.0f, 0.5f, 0.5f, pmod.data());
        CHECK(all_finite(out));
    }

    // 6. SampleOsc, ChambFilter, MoogFilter copy constructors (shared table refcount)
    {
        std::vector<float> sbuf(128 + 16, 0.0f);
        for (int i = 0; i < 128; ++i) {
            sbuf[i] = std::sin(2.0f * kPi * 2.0f * i / 128.0f);
        }
        SampleOsc sa;
        sa.PreComp(sbuf.data(), 128, 0, kSr);
        {
            SampleOsc sb(sa);
            SampleOsc sc;
            sc = sa;
            float sout[16] = {};
            (void)sb.Update(sout, sbuf.data(), 16, 1.0f / 16.0f, 1.0f, 128, 0, 0.0f);
            (void)sc.Update(sout, sbuf.data(), 16, 1.0f / 16.0f, 1.0f, 128, 0, 0.0f);
        }
        float sout[16] = {};
        CHECK(sa.Update(sout, sbuf.data(), 16, 1.0f / 16.0f, 1.0f, 128, 0, 0.0f) == 0);

        ChambFilter ca(kSr, 20.0f);
        {
            ChambFilter cb(ca);
            ChambFilter cc(kSr, 20.0f);
            cc = ca;
            float d[16] = {};
            cb.Update(d, 16, 1.0f / 16.0f, 0.5f, 0.2f);
            cc.UpdateCmp(d, 16, 1.0f / 16.0f, 0.5f, 0.2f);
        }
        float cd[16] = {1.0f};
        ca.Update(cd, 16, 1.0f / 16.0f, 0.5f, 0.2f);
        CHECK(std::isfinite(cd[0]));

        MoogFilter ma(kSr, 20.0f);
        {
            MoogFilter mb(ma);
            MoogFilter mc(kSr, 20.0f);
            mc = ma;
            float d[16] = {};
            mb.Update(d, 16, 1.0f / 16.0f, 0.5f, 0.2f);
            mc.Update(d, 16, 1.0f / 16.0f, 0.5f, 0.2f);
        }
        float md[16] = {1.0f};
        ma.Update(md, 16, 1.0f / 16.0f, 0.5f, 0.2f);
        CHECK(std::isfinite(md[0]));
    }

    std::printf("[PASS] AudioSynth Wave 1 regression tests\n");
}

void test_audioanalysis_wave1() {
    constexpr float kSr = 44100.0f;

    // 1. spec: stale amp[i + 1] on peaks (with and without freq) & log-parabolic denom guard
    {
        constexpr int kSpecN = 256;
        constexpr int kHSize = kSpecN / 2;
        std::vector<float> w(kSpecN + 1), dw(kSpecN + 1), rw(kSpecN + 1), temp(kSpecN);
        float aic[4] = {};
        BlkDsp::hann(w.data(), kSpecN + 1);
        AudioAnalysis::prespec(w.data(), dw.data(), rw.data(), aic, kSpecN);

        std::vector<float> orig(kSpecN);
        for (int i = 0; i < kSpecN; ++i) {
            orig[i] = std::sin(2.0f * kPi * 1000.0f * i / kSr);
        }

        for (bool use_freq : {true, false}) {
            std::vector<float> d = orig;
            std::vector<float> freq(kSpecN, 0.0f);
            std::vector<float> amp(kSpecN, 99.0f);
            AudioAnalysis::spec(d.data(), use_freq ? freq.data() : nullptr,
                                amp.data(), nullptr, kSpecN,
                                w.data(), dw.data(), rw.data(), temp.data(), aic);
            int peak_count = 0;
            for (int i = 1; i < kHSize - 1; ++i) {
                if (amp[i] > 0.0f) {
                    ++peak_count;
                    CHECK(amp[i + 1] == 0.0f);
                }
            }
            CHECK(peak_count >= 1);
        }

        // Subnormal-scale sine with freq == nullptr must yield finite amp
        std::vector<float> tiny(kSpecN);
        for (int i = 0; i < kSpecN; ++i) {
            tiny[i] = 1e-22f * std::sin(2.0f * kPi * 1000.0f * i / kSr);
        }
        std::vector<float> tiny_amp(kSpecN, 99.0f);
        AudioAnalysis::spec(tiny.data(), nullptr, tiny_amp.data(), nullptr, kSpecN,
                            w.data(), dw.data(), rw.data(), temp.data(), aic);
        CHECK(all_finite(tiny_amp));
    }

    // 2. prespec: size < 16 / zero-denominator guards prevent NaN in aic
    {
        for (int sz : {8, 32}) {
            std::vector<float> w(sz + 1), dw(sz + 1), rw(sz + 1);
            float aic[4] = {};
            BlkDsp::hann(w.data(), sz + 1);
            AudioAnalysis::prespec(w.data(), dw.data(), rw.data(), aic, sz);
            for (int i = 0; i < 4; ++i) {
                CHECK(std::isfinite(aic[i]));
            }
            CHECK(all_finite(w) && all_finite(dw) && all_finite(rw));
        }

        std::vector<float> zw(33, 0.0f), dw(33, 0.0f), rw(33, 0.0f);
        float aic[4] = {1.0f, 1.0f, 1.0f, 1.0f};
        AudioAnalysis::prespec(zw.data(), dw.data(), rw.data(), aic, 32);
        for (int i = 0; i < 4; ++i) {
            CHECK(std::isfinite(aic[i]));
        }

        std::vector<float> impw(33, 0.0f);
        impw[16] = 1.0f;
        AudioAnalysis::prespec(impw.data(), dw.data(), rw.data(), aic, 32);
        for (int i = 0; i < 4; ++i) {
            CHECK(std::isfinite(aic[i]));
        }
    }

    // 3. nlms: anti-denormal epsilon kept in denominator across zero-input tail
    {
        constexpr int kN = 64;
        constexpr int kOrd = 4;
        std::vector<float> x(kN, 0.0f), y(kN, 1.0f), e(kN, 0.0f);
        for (int i = 0; i < 16; ++i) {
            x[i] = 10.0f;
        }
        std::vector<float> h(kOrd + 1, 0.0f), c(kOrd, 0.0f);
        AudioAnalysis::nlms(e.data(), x.data(), y.data(), h.data(), c.data(), kN, kOrd, 0.5f);
        CHECK(all_finite(e));
        CHECK(all_finite(h));
    }

    // 4. mqtracks: c[tracks] = -1.0f sentinel, trklink[k] = i, tamp[j] = 0 on crossings
    {
        constexpr int kSpecN = 128;
        constexpr int kHSize = kSpecN / 2;
        std::vector<int> idx(kHSize, 0), link(kHSize, 0);

        // 4a. Stale c[tracks] sentinel test
        {
            std::vector<float> c(kSpecN + 1, 0.0f);
            std::vector<float> freq(kSpecN, 0.0f), amp(kSpecN, 0.0f);
            int trk = 0;
            // Frame 1: 2 close peaks at bins 10 and 11
            freq[10] = 10.0f / 128.0f; amp[10] = 0.8f;
            freq[11] = 0.080f;         amp[11] = 0.7f;
            AudioAnalysis::mqtracks(idx.data(), link.data(), trk, freq.data(), amp.data(), c.data(), kSpecN);
            CHECK(trk == 2);

            // Frame 2: only bin 10 survives
            std::fill(amp.begin(), amp.end(), 0.0f);
            freq[10] = 10.0f / 128.0f; amp[10] = 0.8f;
            AudioAnalysis::mqtracks(idx.data(), link.data(), trk, freq.data(), amp.data(), c.data(), kSpecN);
            CHECK(trk == 1 && idx[0] == 10);

            // Frame 3: bin 10 shifts to 0.0795 (closer to stale c[1]=0.080 than c[0]=0.078125)
            freq[10] = 0.0795f; amp[10] = 0.8f;
            AudioAnalysis::mqtracks(idx.data(), link.data(), trk, freq.data(), amp.data(), c.data(), kSpecN);
            CHECK(trk == 1 && idx[0] == 10 && link[0] == 0);
        }

        // 4b. trklink[k] = i (previous track index, not compacted survival counter)
        {
            std::vector<float> c(kSpecN + 1, 0.0f);
            std::vector<float> freq(kSpecN, 0.0f), amp(kSpecN, 0.0f);
            int trk = 0;
            freq[10] = 10.0f / 128.0f; amp[10] = 0.8f;
            freq[25] = 25.0f / 128.0f; amp[25] = 0.8f;
            AudioAnalysis::mqtracks(idx.data(), link.data(), trk, freq.data(), amp.data(), c.data(), kSpecN);
            CHECK(trk == 2);

            amp[10] = 0.0f; // drop track 0
            AudioAnalysis::mqtracks(idx.data(), link.data(), trk, freq.data(), amp.data(), c.data(), kSpecN);
            CHECK(trk == 1 && idx[0] == 25 && link[0] == 1);
        }

        // 4c. Crossing duplicate prevention (zero tamp[j] on newly born tracks)
        {
            std::vector<float> c(kSpecN + 1, 0.0f);
            std::vector<float> freq(kSpecN, 0.0f), amp(kSpecN, 0.0f);
            int trk = 0;
            freq[40] = 40.0f / 128.0f; amp[40] = 0.8f;
            freq[41] = 41.0f / 128.0f; amp[41] = 0.8f;
            AudioAnalysis::mqtracks(idx.data(), link.data(), trk, freq.data(), amp.data(), c.data(), kSpecN);
            CHECK(trk == 2);

            std::fill(freq.begin(), freq.end(), 0.0f);
            std::fill(amp.begin(), amp.end(), 0.0f);
            freq[39] = 41.0f / 128.0f; amp[39] = 0.8f; // track 1 moves down to 39
            freq[40] = 0.10f;          amp[40] = 0.5f; // new track at 40
            freq[42] = 40.0f / 128.0f; amp[42] = 0.8f; // track 0 moves up to 42
            AudioAnalysis::mqtracks(idx.data(), link.data(), trk, freq.data(), amp.data(), c.data(), kSpecN);
            CHECK(trk == 3);
            for (int a_i = 0; a_i < trk; ++a_i) {
                for (int b_i = a_i + 1; b_i < trk; ++b_i) {
                    CHECK(idx[a_i] != idx[b_i]);
                }
            }
        }
    }

    // 5. lpssynth (gliding): size < 2 continuation layout & worksize == 4 * order
    {
        constexpr int kOrd = 4;
        CHECK(AudioAnalysis::lpssynth_worksize(kOrd) == 4 * kOrd);
        float lsf[kOrd] = {0.08f, 0.16f, 0.28f, 0.40f};
        std::vector<float> sig(16);
        for (int i = 0; i < 16; ++i) {
            sig[i] = 0.1f * std::sin(0.3f * i);
        }

        std::vector<float> out_ref = sig, out_split = sig, out_one = sig;
        std::vector<double> c_ref(2 * kOrd + 1, 0.0), c_split(2 * kOrd + 1, 0.0), c_one(2 * kOrd + 1, 0.0);
        std::vector<double> work(AudioAnalysis::lpssynth_worksize(kOrd), 0.0);

        AudioAnalysis::lpssynth(out_ref.data(), lsf, lsf, c_ref.data(), 16, kOrd, work.data());

        AudioAnalysis::lpssynth(out_split.data(), lsf, lsf, c_split.data(), 8, kOrd, work.data());
        AudioAnalysis::lpssynth(out_split.data() + 8, lsf, lsf, c_split.data(), 1, kOrd, work.data());
        AudioAnalysis::lpssynth(out_split.data() + 9, lsf, lsf, c_split.data(), 7, kOrd, work.data());

        for (int i = 0; i < 16; ++i) {
            AudioAnalysis::lpssynth(out_one.data() + i, lsf, lsf, c_one.data(), 1, kOrd, work.data());
        }

        for (int i = 0; i < 16; ++i) {
            CHECK(std::fabs(out_ref[i] - out_split[i]) < 1e-5f);
            CHECK(std::fabs(out_ref[i] - out_one[i]) < 1e-5f);
        }
        for (int i = 0; i <= 2 * kOrd; ++i) {
            CHECK(std::fabs(c_ref[i] - c_split[i]) < 1e-5);
            CHECK(std::fabs(c_ref[i] - c_one[i]) < 1e-5);
        }
    }

    // 6. fundamental: YIN non-periodic impulse returns {0, 0} & parabolic denom guard
    {
        for (int pos : {0, 128}) {
            std::vector<float> imp(256, 0.0f);
            imp[pos] = 1.0f;
            for (int type = 0; type <= 3; ++type) {
                cpx r = AudioAnalysis::fundamental(imp.data(), 256, type);
                CHECK(std::isfinite(r.re) && std::isfinite(r.im));
                if (type == 3) {
                    CHECK(r.re == 0.0f && r.im == 0.0f);
                }
            }
        }
    }

    // 7. envelope: size <= 0 guard & type != 0 && type != 1 parity
    {
        float c_env = 0.25f;
        AudioAnalysis::envelope(nullptr, nullptr, c_env, 0);
        AudioAnalysis::envelope(nullptr, nullptr, c_env, -4);
        CHECK(c_env == 0.25f);

        std::vector<float> s(64);
        for (int i = 0; i < 64; ++i) {
            s[i] = std::sin(2.0f * kPi * 440.0f * i / kSr);
        }
        std::vector<float> r_neg(64, 0.0f), r_rms(64, 0.0f);
        float c1 = 0.0f, c2 = 0.0f;
        AudioAnalysis::envelope(s.data(), r_neg.data(), c1, 64, 10.0f, 100.0f, -1);
        AudioAnalysis::envelope(s.data(), r_rms.data(), c2, 64, 10.0f, 100.0f, 2);
        for (int i = 0; i < 64; ++i) {
            CHECK(std::fabs(r_neg[i] - r_rms[i]) < 1e-6f);
        }
    }

    // 8. costas: concurrent execution across threads (thread_local RNG)
    {
        auto worker = [&]() {
            std::vector<float> in(256), out(512, 0.0f);
            for (int iter = 0; iter < 50; ++iter) {
                for (int i = 0; i < 256; ++i) {
                    in[i] = std::cos(2.0f * kPi * 1000.0f * i / kSr);
                }
                float f = 1000.0f / kSr, p = 0.0f, c[2] = {};
                AudioAnalysis::costas(in.data(), out.data(), 256, 0.005f, 0.02f, f, p, c);
                CHECK(all_finite(out));
            }
        };
        std::thread t1(worker), t2(worker);
        t1.join();
        t2.join();
    }

    std::printf("[PASS] AudioAnalysis Wave 1 regression tests\n");
}

void test_neuro_edge_and_ica() {
    auto orthonormalize_rows = [](std::vector<float>& mat, int rows, int cols) {
        for (int r = 0; r < rows; ++r) {
            float* row = mat.data() + r * cols;
            for (int prev = 0; prev < r; ++prev) {
                const float* p = mat.data() + prev * cols;
                double d = 0.0;
                for (int c = 0; c < cols; ++c) d += static_cast<double>(row[c]) * p[c];
                for (int c = 0; c < cols; ++c) row[c] -= static_cast<float>(d) * p[c];
            }
            double e = 0.0;
            for (int c = 0; c < cols; ++c) e += static_cast<double>(row[c]) * row[c];
            float inv = (e > 1e-20) ? static_cast<float>(1.0 / std::sqrt(e)) : 0.0f;
            for (int c = 0; c < cols; ++c) row[c] *= inv;
        }
    };

    auto check_orthonormal_ics = [](const std::vector<float>& ics, int m, int vsize) {
        CHECK(all_finite(ics));
        for (int i = 0; i < m; ++i) {
            double norm2 = 0.0;
            for (int c = 0; c < vsize; ++c) {
                double val = ics[i * vsize + c];
                norm2 += val * val;
            }
            CHECK(std::fabs(std::sqrt(norm2) - 1.0) < 1e-3);
            for (int j = i + 1; j < m; ++j) {
                double dot = 0.0;
                for (int c = 0; c < vsize; ++c) {
                    dot += static_cast<double>(ics[i * vsize + c]) * ics[j * vsize + c];
                }
                CHECK(std::fabs(dot) < 1e-3);
            }
        }
    };

    // 1. PCA::ica live-audio separation accuracy (sine + square mixed into 4 channels)
    {
        constexpr int kVsize = 512;
        std::vector<float> s0(kVsize), s1(kVsize);
        for (int k = 0; k < kVsize; ++k) {
            s0[k] = std::sin(2.0f * kPi * 7.0f * k / kVsize);
            float ph = std::fmod(19.0f * k / kVsize, 1.0f);
            s1[k] = (ph < 0.5f) ? 1.0f : -1.0f;
        }
        // Normalize reference sources to unit norm for correlation check
        BlkDsp::normalize(s0.data(), kVsize);
        BlkDsp::normalize(s1.data(), kVsize);

        // Symmetric 4-channel mixture (zero cross-channel mean)
        std::vector<float> mix(4 * kVsize);
        for (int k = 0; k < kVsize; ++k) {
            mix[0 * kVsize + k] =  0.8f * s0[k] + 0.6f * s1[k];
            mix[1 * kVsize + k] = -0.8f * s0[k] + 0.6f * s1[k];
            mix[2 * kVsize + k] =  0.5f * s0[k] - 0.8f * s1[k];
            mix[3 * kVsize + k] = -0.5f * s0[k] - 0.8f * s1[k];
        }
        std::vector<float> pcs(2 * kVsize, 0.0f), mean(kVsize, 0.0f), var(2, 0.0f);
        int ncomp = PCA::pcomp(pcs.data(), mean.data(), var.data(), mix.data(), kVsize, 4, 2);
        CHECK(ncomp == 2);
        std::vector<float> ics(2 * kVsize, 0.0f);
        PCA::ica(ics.data(), pcs.data(), kVsize, 2, 2);
        check_orthonormal_ics(ics, 2, kVsize);

        float c00 = std::fabs(BlkDsp::dotp(ics.data(), s0.data(), kVsize));
        float c01 = std::fabs(BlkDsp::dotp(ics.data(), s1.data(), kVsize));
        float c10 = std::fabs(BlkDsp::dotp(ics.data() + kVsize, s0.data(), kVsize));
        float c11 = std::fabs(BlkDsp::dotp(ics.data() + kVsize, s1.data(), kVsize));
        bool matched = (c00 > 0.95f && c11 > 0.95f) || (c01 > 0.95f && c10 > 0.95f);
        CHECK(matched);
    }

    // 2. PCA::ica pure Gaussian noise stress test (previously hung in ~35% of 4ch trials)
    {
        std::mt19937 rng(1000);
        std::normal_distribution<float> gauss(0.0f, 1.0f);
        for (int trial = 0; trial < 40; ++trial) {
            constexpr int kN = 4, kV = 128;
            std::vector<float> pcs(kN * kV), ics(kN * kV, 0.0f);
            for (float& x : pcs) x = gauss(rng);
            orthonormalize_rows(pcs, kN, kV);
            PCA::ica(ics.data(), pcs.data(), kV, kN, kN);
            check_orthonormal_ics(ics, kN, kV);
        }
        for (int trial = 0; trial < 40; ++trial) {
            constexpr int kN = 2, kV = 64;
            std::vector<float> pcs(kN * kV), ics(kN * kV, 0.0f);
            for (float& x : pcs) x = gauss(rng);
            orthonormalize_rows(pcs, kN, kV);
            PCA::ica(ics.data(), pcs.data(), kV, kN, kN);
            check_orthonormal_ics(ics, kN, kV);
        }
    }

    // 3. PCA::ica mixed live audio (sine + Laplace speech-like + 2 Gaussian room-noise channels)
    {
        std::mt19937 rng(3000);
        std::normal_distribution<float> gauss(0.0f, 1.0f);
        std::uniform_real_distribution<float> uni(1e-6f, 1.0f);
        for (int trial = 0; trial < 20; ++trial) {
            constexpr int kN = 4, kV = 128;
            std::vector<float> pcs(kN * kV), ics(kN * kV, 0.0f);
            for (int k = 0; k < kV; ++k) {
                pcs[0 * kV + k] = std::sin(2.0f * kPi * (3 + trial % 5) * k / kV) + 0.3f * gauss(rng);
                float sgn = (uni(rng) > 0.5f) ? 1.0f : -1.0f;
                pcs[1 * kV + k] = sgn * (-std::log(uni(rng)));
                pcs[2 * kV + k] = gauss(rng);
                pcs[3 * kV + k] = gauss(rng);
            }
            orthonormalize_rows(pcs, kN, kV);
            PCA::ica(ics.data(), pcs.data(), kV, kN, kN);
            check_orthonormal_ics(ics, kN, kV);
        }
    }

    // 4. PCA::ica zero-collapse, rank-deficient, and degenerate dimension inputs
    {
        constexpr int kV = 64;
        std::vector<float> ics(4 * kV, 0.0f);

        // Silent (all-zero) PCs
        std::vector<float> zero_pcs(2 * kV, 0.0f);
        PCA::ica(ics.data(), zero_pcs.data(), kV, 2, 2);
        CHECK(all_finite(ics));

        // Identical / collinear PCs
        std::vector<float> col_pcs(2 * kV);
        for (int k = 0; k < kV; ++k) {
            float val = std::sin(2.0f * kPi * 5.0f * k / kV);
            col_pcs[k] = val;
            col_pcs[kV + k] = val;
        }
        BlkDsp::normalize(col_pcs.data(), kV);
        BlkDsp::normalize(col_pcs.data() + kV, kV);
        PCA::ica(ics.data(), col_pcs.data(), kV, 2, 2);
        CHECK(all_finite(ics));

        // Saturated square wave + silent second PC (previously 100% deterministic infinite loop)
        std::vector<float> sat_pcs(2 * kV, 0.0f);
        for (int k = 0; k < kV; ++k) {
            sat_pcs[k] = (std::sin(2.0f * kPi * 5.0f * k / kV) >= 0.0f) ? 10.0f : -10.0f;
        }
        PCA::ica(ics.data(), sat_pcs.data(), kV, 2, 2);
        CHECK(all_finite(ics));

        // Extreme unnormalized amplitude (guards SSE2 qdtanh overflow)
        std::vector<float> huge_pcs(2 * kV, 0.0f);
        for (int k = 0; k < kV; ++k) {
            huge_pcs[k] = (k % 2 == 0) ? 1e7f : -1e7f;
            huge_pcs[kV + k] = (k % 4 < 2) ? 1e7f : -1e7f;
        }
        PCA::ica(ics.data(), huge_pcs.data(), kV, 2, 2);
        CHECK(all_finite(ics));

        // Constant DC PCs
        std::vector<float> dc_pcs(2 * kV, 1.0f / std::sqrt(static_cast<float>(kV)));
        PCA::ica(ics.data(), dc_pcs.data(), kV, 2, 2);
        CHECK(all_finite(ics));

        // Single channel (n == 1, m == 1) and m > n (m = 4, n = 2)
        std::vector<float> one_ic(kV, 0.0f);
        PCA::ica(one_ic.data(), col_pcs.data(), kV, 1, 1);
        CHECK(all_finite(one_ic));
        PCA::ica(ics.data(), col_pcs.data(), kV, 4, 2);
        CHECK(all_finite(ics));

        // vsize < n (samples < channels)
        std::vector<float> short_pcs = {1.0f, 0.0f, 0.0f, 1.0f, 0.7071f, 0.7071f, 0.7071f, -0.7071f};
        std::vector<float> short_ics(8, 0.0f);
        PCA::ica(short_ics.data(), short_pcs.data(), 2, 4, 4);
        CHECK(all_finite(short_ics));

        // Zero / negative dimensions must be safe no-ops
        PCA::ica(ics.data(), col_pcs.data(), 0, 2, 2);
        PCA::ica(ics.data(), col_pcs.data(), -4, 2, 2);
        PCA::ica(ics.data(), col_pcs.data(), kV, 0, 2);
        PCA::ica(ics.data(), col_pcs.data(), kV, -1, 2);
        PCA::ica(ics.data(), col_pcs.data(), kV, 2, 0);
        PCA::ica(ics.data(), col_pcs.data(), kV, 2, -2);
    }

    // 5. PCA::pcomp accuracy (normalized init) & rank-deficient detection
    {
        // 16-D dataset with dominant axis e_0 (variance ~16x larger than others)
        constexpr int kVsize = 16, kVecs = 64;
        std::mt19937 rng(7);
        std::normal_distribution<float> gauss(0.0f, 1.0f);
        std::vector<float> base(kVecs * kVsize);
        for (int v = 0; v < kVecs; ++v) {
            base[v * kVsize + 0] = 4.0f * gauss(rng);
            for (int c = 1; c < kVsize; ++c) {
                base[v * kVsize + c] = 0.5f * gauss(rng);
            }
        }
        for (int run = 0; run < 10; ++run) {
            std::vector<float> d = base;
            std::vector<float> pcs(kVsize, 0.0f), mean(kVsize, 0.0f), var(1, 0.0f);
            int nc = PCA::pcomp(pcs.data(), mean.data(), var.data(), d.data(), kVsize, kVecs, 1);
            CHECK(nc == 1);
            CHECK(all_finite(pcs) && all_finite(mean) && all_finite(var));
            CHECK(std::fabs(pcs[0]) > 0.95f);
        }

        // Rank-2 4-channel live audio (duplicate channel + pure DC channel)
        constexpr int kLen = 128;
        std::vector<float> live(4 * kLen);
        for (int k = 0; k < kLen; ++k) {
            float a = std::sin(2.0f * kPi * 5.0f * k / kLen);
            float b = std::sin(2.0f * kPi * 13.0f * k / kLen);
            live[0 * kLen + k] = a + b;
            live[1 * kLen + k] = a - b;
            live[2 * kLen + k] = a + b; // duplicate of ch0
            live[3 * kLen + k] = 0.5f;  // pure DC
        }
        std::vector<float> pcs(4 * kLen, 0.0f), mean(kLen, 0.0f), var(4, 0.0f);
        int nc = PCA::pcomp(pcs.data(), mean.data(), var.data(), live.data(), kLen, 4, 4);
        CHECK(nc == 2);
        std::vector<float> ics(2 * kLen, 0.0f);
        PCA::ica(ics.data(), pcs.data(), kLen, nc, nc);
        check_orthonormal_ics(ics, nc, kLen);

        // Silent, constant-DC, and zero/negative dimension guards
        std::vector<float> silent(2 * 32, 0.0f), dc(2 * 32, 0.75f);
        std::vector<float> spcs(2 * 32, 0.0f), smean(32, 0.0f), svar(2, 0.0f);
        CHECK(PCA::pcomp(spcs.data(), smean.data(), svar.data(), silent.data(), 32, 2, 2) == 0);
        CHECK(all_finite(smean));
        CHECK(PCA::pcomp(spcs.data(), smean.data(), svar.data(), dc.data(), 32, 2, 2) == 0);
        CHECK(all_finite(smean));
        CHECK(PCA::pcomp(spcs.data(), smean.data(), svar.data(), silent.data(), 32, 0, 2) == 0);
        CHECK(PCA::pcomp(spcs.data(), smean.data(), svar.data(), silent.data(), 0, 2, 2) == 0);
        CHECK(PCA::pcomp(spcs.data(), smean.data(), svar.data(), silent.data(), 32, 2, 0) == 0);
    }

    // 6. Neurons, Axons, and Kohonen safety guards
    {
        // Neurons zero-initializes n[1..k]
        Neurons layer(4, NT_SIG);
        CHECK(layer.GetNofNeurons() == 4);
        CHECK(layer.n[0] == 1.0f);
        for (int i = 1; i <= 4; ++i) {
            CHECK(layer.n[i] == 0.0f);
        }
        Axons rec(&layer, &layer);
        rec.FeedForward();
        for (int i = 1; i <= 4; ++i) {
            CHECK(std::isfinite(layer.n[i]));
        }

        // Axons with NULL layer or 0-neuron output layer must not crash or read uninitialized blon
        Neurons zero_layer(0, NT_LIN);
        Axons ax_null(nullptr, &layer);
        Axons ax_zero(&layer, &zero_layer);
        float wbuf[8] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f, 7.0f, 8.0f};
        Axons* bad_axons[2] = {&ax_null, &ax_zero};
        for (Axons* ax : bad_axons) {
            ax->Reset(WI_ZERO);
            ax->FeedForward();
            ax->EnableBatchLearning();
            ax->DisableBatchLearning();
            ax->BackPropagate(0.1f, wbuf, true);
            ax->Hebb(0.1f);
            ax->GHA(0.1f);
            ax->ReadInputWeights(wbuf, 0);
            ax->WriteInputWeights(wbuf, 0);
            ax->ReadOutputWeights(wbuf, 1);
            ax->WriteOutputWeights(wbuf, 1);
        }

        // Kohonen zero-node / zero-vsize construction & destruction (uninitialized cnt regression)
        {
            Kohonen k0(0, 4, 0.1f);
            Kohonen k1(4, 0, 0.1f);
            Kohonen k2(-2, 4, 0.1f);
            float vec[4] = {1.0f, 2.0f, 3.0f, 4.0f};
            CHECK(k0.GetNode(vec) == -1);
            CHECK(k1.GetNode(vec) == -1);
            CHECK(k2.GetNode(vec) == -1);
            k0.Learn(vec);
            k1.Reset();
        }

        // Kohonen::KMeans negative/zero vecs followed by Learn must not under-write w
        {
            Kohonen som(2, 2, 0.2f);
            float vec[2] = {0.5f, -0.5f};
            int kmnode[2] = {};
            CHECK(som.KMeans(vec, -1, kmnode) == 0);
            CHECK(som.KMeans(vec, 0, kmnode) == 0);
            som.Learn(vec);
            float out_w[2] = {};
            int node = som.GetNode(vec);
            CHECK(node >= 0 && node < 2);
            som.GetVector(out_w, node);
            CHECK(std::isfinite(out_w[0]) && std::isfinite(out_w[1]));
        }
    }

    std::printf("[PASS] Neuro edge cases & FastICA live-audio stress tests\n");
}

} // namespace

int main() {
    test_blkdsp();
    test_blkdsp_wave1();
    test_specmath();
    test_specmath_wave2();
    test_audiosynth();
    test_audiosynth_wave1();
    test_audioanalysis();
    test_audioanalysis_wave1();
    test_audioanalysis_rt_overloads();
    test_degenerate_inputs();
    test_audiofile();
    test_audiofile_wave2();
    test_neuro();
    test_neuro_edge_and_ica();
    std::printf("All core tests passed.\n");
    return 0;
}
