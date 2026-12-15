#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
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

    // 2. Basic vector ops: set, add, mul, rms
    std::vector<float> a(64), b(64);
    BlkDsp::set(a.data(), 2.0f, static_cast<int>(a.size()));
    BlkDsp::set(b.data(), 3.0f, static_cast<int>(b.size()));
    BlkDsp::add(a.data(), b.data(), static_cast<int>(a.size())); // a = 5.0
    BlkDsp::mul(a.data(), 0.5f, static_cast<int>(a.size()));     // a = 2.5
    CHECK(std::fabs(a[0] - 2.5f) < 1e-6f);
    CHECK(std::fabs(BlkDsp::rms(a.data(), static_cast<int>(a.size())) - 2.5f) < 1e-5f);

    // 3. Static biquad filter (simple 1st-order lowpass expressed as biquad)
    std::vector<float> sig(128, 1.0f);
    double ba[3] = {1.0, -0.5, 0.0};
    double bb[3] = {0.5, 0.0, 0.0};
    double bc[2] = {0.0, 0.0};
    BlkDsp::biquad(sig.data(), static_cast<int>(sig.size()), ba, bb, bc);
    CHECK(all_finite(sig));
    CHECK(std::fabs(sig.back() - 1.0f) < 1e-4f); // DC gain = 0.5 / (1 - 0.5) = 1.0

    // 4. Static all-pole IIR filter: H(z) = 1 / (1 - 0.5 z^-1)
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

    std::printf("[PASS] BlkDsp\n");
}

void test_specmath() {
    // Fast approximations within documented accuracy bounds
    CHECK(std::fabs(SpecMath::fexp(1.0f) - std::exp(1.0f)) < 1e-4f);
    CHECK(std::fabs(SpecMath::qdexp(2.0f) - std::exp(2.0f)) < 2e-3f);
    CHECK(std::fabs(SpecMath::qdtanh(0.5f) - std::tanh(0.5f)) < 0.04f);
    CHECK(std::fabs(SpecMath::qdatan2f(1.0f, 1.0f) - (kPi * 0.25f)) < 0.08f);

    // Special functions
    CHECK(std::fabs(SpecMath::erf(0.0)) < 1e-12);
    CHECK(std::fabs(SpecMath::erf(1.0) - std::erf(1.0)) < 1e-6);
    CHECK(std::fabs(SpecMath::asinh(1.5) - std::asinh(1.5)) < 1e-6);

    // Fast double-to-int conversions & split
    CHECK(SpecMath::fdtoi(3.6) == 4);
    CHECK(SpecMath::fdtoi(-3.6) == -4);
    CHECK(SpecMath::ffdtoi(3.9) == 3);
    double val = 12.75;
    int ipart = SpecMath::fsplit(val);
    CHECK(ipart == 12);
    CHECK(std::fabs(val - 0.75) < 1e-12);

    std::printf("[PASS] SpecMath\n");
}

void test_audiosynth() {
    constexpr float kSr = 44100.0f;
    constexpr int kBlock = 256;
    constexpr float kInvBlock = 1.0f / static_cast<float>(kBlock);

    // 1. VAOsc (sawtooth: shape=0, and pulse: shape=1)
    VAOsc osc(10000.0f, 20.0f, kSr);
    osc.SetShape(0);
    osc.SetPhase(0.0f);
    std::vector<float> buf(kBlock, 0.0f);
    std::vector<int> pmod(kBlock, 0);
    osc.Update(buf.data(), kBlock, kInvBlock, 0.5f, 0.5f, pmod.data());
    CHECK(all_finite(buf));
    CHECK(rms_energy(buf) > 0.05f);

    osc.SetShape(1);
    osc.SetPhase(0.0f);
    std::vector<float> pulse_buf(kBlock, 0.0f);
    osc.Update(pulse_buf.data(), kBlock, kInvBlock, 0.5f, 0.35f, pmod.data());
    CHECK(all_finite(pulse_buf));
    CHECK(rms_energy(pulse_buf) > 0.05f);

    // 2. SampleOsc (exercises union { icstdsp_int64 idx; unsigned int idxint[2]; } on ARM64)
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

    // 3. MoogFilter
    MoogFilter moog(kSr, 20.0f);
    std::vector<float> moog_buf = buf;
    moog.Update(moog_buf.data(), kBlock, kInvBlock, 0.5f, 0.3f);
    CHECK(all_finite(moog_buf));
    CHECK(rms_energy(moog_buf) > 0.01f);

    // 4. ChambFilter (linear + compressed)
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

    std::printf("[PASS] AudioSynth\n");
}

void test_audioanalysis() {
    // 1. Fundamental frequency detection on a pure sine wave
    constexpr float kSr = 44100.0f;
    constexpr float kTargetHz = 440.0f;
    constexpr int kSize = 2048;
    std::vector<float> sine(kSize);
    for (int i = 0; i < kSize; ++i) {
        sine[i] = std::sin(2.0f * kPi * kTargetHz * i / kSr);
    }
    // Biased Cauchy-Schwarz (default, type=2) and YIN (type=3) resolve fundamental without subharmonic ambiguity
    for (int type : {2, 3}) {
        cpx res = AudioAnalysis::fundamental(sine.data(), kSize, type);
        float est_hz = res.re * kSr;
        CHECK(std::isfinite(est_hz));
        CHECK(std::fabs(est_hz - kTargetHz) < 1.0f);
        CHECK(res.im > 0.99f);
    }
    // Unbiased schemes (type=0,1) should still yield finite frequency and high tonality
    for (int type : {0, 1}) {
        cpx res = AudioAnalysis::fundamental(sine.data(), kSize, type);
        CHECK(std::isfinite(res.re) && res.re > 0.0f);
        CHECK(res.im > 0.99f);
    }

    // 2. LPC analysis + direct-form synthesis round-trip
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
    CHECK(durbin.re < 1.0f); // stable solution (1.0f indicates unstable)

    std::vector<float> proc = orig;
    std::vector<float> c_ana(kOrder, 0.0f);
    AudioAnalysis::lpanalyze(proc.data(), c_ana.data(), a.data(), kLpcN, kOrder);
    CHECK(all_finite(proc));

    std::vector<double> c_syn(kOrder, 0.0);
    AudioAnalysis::lpdsynth(proc.data(), c_syn.data(), a.data(), kLpcN, kOrder);
    CHECK(all_finite(proc));

    double max_err = 0.0;
    for (int i = 0; i < kLpcN; ++i) {
        double err = std::fabs(static_cast<double>(proc[i]) - static_cast<double>(orig[i]));
        if (err > max_err) {
            max_err = err;
        }
    }
    CHECK(max_err < 1e-4);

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

void test_neuro() {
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

    // Neuron indices are 1..k (index 0 is constant bias node)
    in_layer.n[1] = 0.25f;
    in_layer.n[2] = -0.5f;
    in_layer.n[3] = 0.75f;
    in_layer.n[4] = -0.1f;

    ax1.FeedForward();
    ax2.FeedForward();

    for (int i = 1; i <= 2; ++i) {
        float y = out_layer.n[i];
        CHECK(std::isfinite(y));
        CHECK(y >= -1.0f && y <= 1.0f);
    }

    std::printf("[PASS] Neuro\n");
}

} // namespace

int main() {
    test_blkdsp();
    test_specmath();
    test_audiosynth();
    test_audioanalysis();
    test_audiofile();
    test_neuro();
    std::printf("All core tests passed.\n");
    return 0;
}
