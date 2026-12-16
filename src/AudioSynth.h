/**
 * @file AudioSynth.h
 * @brief Real-time audio synthesis building blocks: oscillators, filters, delays, envelopes, and modulators.
 *
 * Module-wide conventions:
 * - Sample rate (`smprate`) must be `> 0`.
 * - Nominal audio and control data range is `-1.0f .. 1.0f`.
 * - All methods clip out-of-range control inputs to their individual valid ranges.
 * - `Update()` methods linearly glide control parameters from the previous to the target
 *   value across the audio block; other setter methods create smooth transitions where musically appropriate.
 * - Single-producer/single-consumer (SPSC) thread safety: `Update()` can run concurrently with
 *   control/setter methods called from another thread. `WaveOsc`, `Envelope`, `FMOsc`, `VAOsc`,
 *   and `RawSawOsc` use C++11 `std::atomic` synchronization (safe on ARM64 and other weak
 *   memory-ordering architectures) and are non-copyable. Arbitrary multi-writer access requires
 *   external synchronization.
 *
 * This code is part of the ICST DSP Library. It is released under the
 * 2-clause BSD license.
 * Copyright (c) 2008-2010, Zurich University of the Arts, Beat Frei.
 * Copyright (c) 2011-2026, Zurich University of the Arts, Stefano Papetti.
 * All rights reserved.
 */

#ifndef _ICST_DSPLIB_AUDIOSYNTH_INCLUDED
#define _ICST_DSPLIB_AUDIOSYNTH_INCLUDED

#include <atomic>

namespace icstdsp {		// begin library specific namespace

/**
 * @brief Anti-aliased wavetable oscillator with crossfading between tables and pitch-dependent table switching.
 *
 * Control characteristics: `pitch` and `pitchmod` exponential, `wave` linear.
 * Phase modulation input maps `int(-2^31 .. 2^31-1)` to `phase(-pi .. pi)`.
 *
 * @note Uses C++11 `std::atomic` for SPSC thread safety between SetPhase() and Update()
 *       (safe on ARM64 / weak memory models). Non-copyable.
 */
class WaveOsc
{
public:
	/**
	 * @brief Creates a wavetable oscillator.
	 * @param[in] tablesize Size of a single wave (power of 2 greater than 2).
	 * @param[in] tables    Number of waves per wavetable (`1..65536`).
	 * @param[in] maxpitch  Maximum oscillator frequency in Hz.
	 * @param[in] minpitch  Minimum oscillator frequency in Hz.
	 * @param[in] smprate   Sample rate in Hz (`> 0`).
	 */
	WaveOsc(		int tablesize,
					int tables,
					float maxpitch,
					float minpitch,
					float smprate	);
	/** @brief Destroys the oscillator and frees internal wavetable memory. */
	~WaveOsc();
	/**
	 * @brief Loads a wavetable slot from its harmonic spectrum and normalizes it internally to RMS = `0.5`.
	 * @param[in] d   Complex half spectrum `d[0..tablesize-1] = {A1, B1, ..., A_{tablesize/2}, B_{tablesize/2}}`,
	 *                where `Ax` and `Bx` are the cosine and sine amplitudes of the x-th harmonic.
	 * @param[in] idx Wave slot index (`0..tables-1`).
	 */
	void LoadTable(
					float* d,
					int idx			);
	/**
	 * @brief Sets the oscillator phase synchronously on the next Update() call.
	 * @param[in] phase Wave pointer position in `0` (start) .. `1.0f` (end).
	 */
	void SetPhase(	float phase		);
	/**
	 * @brief Audio and control update.
	 * @param[out] d        Audio output buffer `d[0..samples-1]`.
	 * @param[in]  samples  Number of samples to generate.
	 * @param[in]  invsmp   Reciprocal block length `1.0f / (float)samples`.
	 * @param[in]  pitch    Static pitch control in `0` (`minpitch`) .. `1.0f` (`maxpitch`).
	 * @param[in]  pitchmod Exponential pitch modulation control in `-1.0f .. 1.0f`.
	 * @param[in]  wave     Linear wave selection control in `0` (`wave[0]`) .. `1.0f` (`wave[tables-1]`).
	 * @param[in]  pmod     Audio-rate phase modulation input `pmod[0..samples-1]` in `-2^31 (-pi) .. 2^31-1 (pi)`.
	 */
	void Update(
					float* d,
					int samples,
					float invsmp,
					float pitch,
					float pitchmod,
					float wave,
					int* pmod		);
private:
	float* table;						// wavetable data
	int ssize;							// total wavetable size
	int tsize;							// wavetable size per pitch version
	int wsize;							// wave size
	int wtables;						// number of waves per pitch version
	int pblocks;						// number of pitch versions 
	float gamma;						// frequency range per pitch version
	float alpha;						// pitch switching aux variable
	float beta;							// aux variable used by LoadTable
	float pcrit;						// switch waves above this pitch
	int phi;							// phase accumulator
	int pshift;							// p.a. to wave shift factor
	int pmask;							// p.a. to wave frac mask
	float pscl;							// p.a. to wave frac factor
	float pconv;						// pitch conversion factor
	float pmin;							// minimum pitch
	int dphi;							// phase increment
	float pbkconv;						// pitch block conversion factor
	int w;								// control dependent wave selector
	int wshift;							// c.d.w.s. to wave shift factor
	int wmask;							// c.d.w.s. to wave frac mask
	float wscl;							// c.d.w.s. to wave frac factor
	double wconv;						// control input to wave no factor
	int pccnt2;							// SetPhase aux variable
	std::atomic<int> nphi;				// SetPhase target phase
	std::atomic<int> pccnt1;			// SetPhase sync counter
	WaveOsc& operator = (const WaveOsc& src);	// do not allow copies
	WaveOsc(const WaveOsc& src);				// and assignments
};

/**
 * @brief Band-limited ring modulator with prefilters (zero at `fs/2`), correction postfilter, and 5 Hz DC trap.
 */
class RingMod
{
public:
	/**
	 * @brief Creates a ring modulator.
	 * @param[in] smprate Sample rate in Hz (`> 0`).
	 */
	RingMod(float smprate);
	/**
	 * @brief Ring-modulates @p in1 and @p in2 into @p out.
	 * @param[in]  in1     Audio input 1 `in1[0..samples-1]`.
	 * @param[in]  in2     Audio input 2 `in2[0..samples-1]`.
	 * @param[out] out     Audio output `out[0..samples-1]`.
	 * @param[in]  samples Number of samples to process.
	 * @note Anti-denormal scheme adds output noise spectrally concentrated at `0` and `fs/2` (amplitude ~`1e-15`).
	 */
	void Update(float* in1,
				float* in2,
				float* out,
				int samples);
private:
	float in1d,in2d,od,dc,a;
	int adidx;
	float adtab[16];
};

/**
 * @brief White and pink audio noise generator.
 *
 * - White noise: uniformly distributed in `-1..1`, RMS amplitude `0.577`.
 * - Pink noise: accuracy `+/- 0.3 dB` over `0.00045..0.45 * fs`, RMS amplitude `0.577`.
 */
class Noise
{
public:
	/** @brief Creates a noise generator. */
	Noise();
	/**
	 * @brief Selects the noise color.
	 * @param[in] type Noise type: `0` white, `1` pink.
	 */
	void SetType(int type);
	/**
	 * @brief Generates noise samples.
	 * @param[out] out     Audio output buffer `out[0..samples-1]`.
	 * @param[in]  samples Number of samples to generate.
	 */
	void Update(float* out,
				int samples);
private:
	int ntype;
	float s1,s2,s3;
};

/**
 * @brief Static integer delay line with clickless delay-time switching.
 *
 * Implements clickless delay-time changes via:
 * 1. Crossfade delayed signal to `in * zlevel` over 20 ms.
 * 2. Wait for the new delay time.
 * 3. Crossfade back to the delayed signal over 20 ms.
 *
 * @note Delay is non-copyable.
 */
class Delay
{
public:
	/**
	 * @brief Creates a static delay line.
	 * @param[in] maxlen  Maximum delay time in samples.
	 * @param[in] smprate Sample rate in Hz (`> 0`).
	 * @param[in] zlevel  Audio thru gain during delay-time transitions (default: `1.0f`).
	 */
	Delay(	int maxlen,
			float smprate,
			float zlevel=1.0f	);
	/** @brief Destroys the delay line and frees its ring buffer. */
	~Delay();
	/**
	 * @brief Sets the target delay time in samples.
	 * @param[in] dlen Delay time in samples.
	 */
	void SetType(int dlen);
	/**
	 * @brief Processes a block through the delay line.
	 * @param[in]  in      Audio input `in[0..samples-1]`.
	 * @param[out] out     Audio output `out[0..samples-1]`.
	 * @param[in]  samples Number of samples to process.
	 */
	void Update(float* in,
				float* out,
				int samples);
private:
	float* d;
	float a,invxflen,zlev;
	int cp,len,mlen,tlen,nlen,state,cntdwn,xflen;
	Delay& operator = (const Delay& src);
	Delay(const Delay& src);				
};

/**
 * @brief Time-varying fractional delay line using 1st-order allpass interpolation.
 *
 * @note VarDelay is non-copyable.
 */
class VarDelay
{
public:
	/**
	 * @brief Creates a time-varying delay line.
	 * @param[in] maxlen Maximum delay time in samples.
	 */
	VarDelay(float maxlen);
	/** @brief Destroys the delay line and frees its internal buffer. */
	~VarDelay();
	/**
	 * @brief Processes a block with smoothly gliding fractional delay time.
	 * @param[in]  in      Audio input `in[0..samples-1]`.
	 * @param[out] out     Audio output `out[0..samples-1]`.
	 * @param[in]  samples Number of samples to process.
	 * @param[in]  invsmp  Reciprocal block length `1.0f / (float)samples`.
	 * @param[in]  length  Target delay time in samples.
	 * @note Anti-denormal scheme adds output noise spectrally concentrated at `0` and `fs/2` (amplitude ~`1e-15`).
	 */
	void Update(float* in,
				float* out,
				int samples,
				float invsmp,
				float length);
private:
	float* d;							
	float outd,dscl,dscl2,llim;
	int wrapmask,widx,delay,dshift,dmask,adidx;
	float adtab[16];
	VarDelay& operator = (const VarDelay& src);	
	VarDelay(const VarDelay& src);
};

/**
 * @brief High-quality sample playback oscillator with precompensation, looping, and reverse playback.
 *
 * Usage:
 * 1. Call PreComp() once to prepare a sample buffer (requires 16 extra guard floats at the end).
 * 2. Call Update() repeatedly with desired transposition, loop, and start/end parameters.
 *
 * Loop modes:
 * - **Loop end >= 8 samples before sample end (recommended):** fractional and integer loop lengths
 *   are supported, and switching to unlooped playback works without re-running PreComp().
 * - **Loop end < 8 samples from sample end:** integer loop lengths only; specify `looplen` in PreComp(),
 *   and reload via PreComp() before switching back to unlooped playback.
 * - Reverse playback (`transpose < 0`, speed `|transpose|`) does not support looping.
 */
class SampleOsc
{
public:
	/**
	 * @brief Creates a sample playback oscillator.
	 * @note Constructing the first instance takes extra time to initialize a shared interpolation table.
	 */
	SampleOsc();
	/** @brief Copies a sample playback oscillator, preserving playback state and incrementing the shared table reference count. */
	SampleOsc(const SampleOsc& src);
	/** @brief Assigns a sample playback oscillator's playback state. */
	SampleOsc& operator = (const SampleOsc& src) = default;
	/** @brief Destroys the oscillator (releases the shared table when the last instance is destroyed). */
	~SampleOsc();
	/**
	 * @brief Precompensates a sample buffer in place before playback.
	 * @param[in,out] d       Sample buffer allocated for at least `length + 16` floats;
	 *                        `d[0..length-1]` holds the original sample and `d[0..length+15]` receives the precompensated data.
	 * @param[in]     length  Original sample length in samples.
	 * @param[in]     looplen Loop length in samples (specify if `loop end > length - 8`; default: `0`).
	 * @param[in]     srate   Original sample rate in Hz if known (default: `0`).
	 */
	void PreComp(	float* d,
					int length,
					int looplen=0,
					float srate=0	);
	/**
	 * @brief Renders transposed audio from a precompensated sample buffer.
	 * @param[out] out       Audio output `out[0..samples-1]`.
	 * @param[in]  d         Precompensated sample buffer `d[0..length+15]`.
	 * @param[in]  samples   Number of samples to generate.
	 * @param[in]  invsmp    Reciprocal block length `1.0f / (float)samples`.
	 * @param[in]  transpose Playback speed multiplier (`< 0` for reverse playback).
	 * @param[in]  endpos    End position (also loop end) in `0..length`.
	 * @param[in]  startpos  `>= 0` jumps to that start position; `< 0` continues from current position (default: `-1`).
	 * @param[in]  looplen   Loop length in samples (`0` disables looping; default: `0`).
	 * @return Playback state: `0` normal, `1` sample end reached, `-1` sample start reached in reverse.
	 * @note When returning `-1` or `1`, subsequent Update() calls zero @p out with negligible CPU load
	 *       until `startpos >= 0` is given or the playback direction changes.
	 */
	int Update(		float* out,
					float* d,
					int samples,
					float invsmp,
					float transpose,
					int endpos,
					int startpos=-1,
					float looplen=0	);
private:
	static int instances;				// number of object instances
	static float* c;					// interpolation coefficients
	union {								// sample index
		icstdsp_int64 idx;				//
		unsigned int idxint[2];			//
	};									//
	icstdsp_int64 didx;					// sample index increment
};

/** @name Envelope global parameter IDs
 *  @{
 */
const int ENVELOPE_LMOD	= 3;			///< Level modulation intensity (`0..1.0f`, linear).
const int ENVELOPE_RELSEG = 6;			///< Release segment index (`0..maxsegs`).
/** @} */

/** @name Envelope segment-specific parameter IDs
 *  @{
 */
const int ENVELOPE_TIME	= 0;			///< Segment time constant (`0..1.0f`, exponential).
const int ENVELOPE_TMOD	= 1;			///< Time modulation intensity (`-1.0f..1.0f`, exponential).
const int ENVELOPE_LEVEL = 2;			///< Segment end level (`-1.0f..1.0f`, linear).
const int ENVELOPE_STYPE = 4;			///< Segment shape type (any `ENVELOPE_ST_*` constant).
const int ENVELOPE_NEXTS = 5;			///< Next segment index (`0..maxsegs`).
/** @} */

/** @name Envelope segment shape type IDs
 *  @{
 */
const float ENVELOPE_ST_CONCAVE = 0;			///< Finite line segment with rounded start.
const float ENVELOPE_ST_CONVEX = 1.0f;			///< Finite line segment with rounded end.
const float ENVELOPE_ST_CLASSICATTACK = 2.0f;	///< Attack shape of classic ADSR generator.
const float ENVELOPE_ST_LINEAR = 3.0f;			///< Finite linear segment.
const float ENVELOPE_ST_SIGMOID = 4.0f;			///< Finite S-shaped segment.
const float ENVELOPE_ST_INFINITEEXP = 5.0f;		///< Infinite exponential asymptote.
/** @} */

/** @name Envelope preset IDs
 *  @{
 */
const int ENVELOPE_P_ADSR = 0;			///< Classic ADSR (segments: `0` attack, `1` decay+sustain, `2` release).
const int ENVELOPE_P_ABDSR = 1;			///< ADSR with linear breakpoint (`0` attack, `1` breakpoint, `2` decay+sustain, `3` release).
/** @} */

/**
 * @brief Multi-segment envelope generator with exponential time and linear level controls.
 *
 * Special segment indices:
 * - `0`: attack segment, triggered by `Event(0)`.
 * - Release segment (configured via `SetParam(ENVELOPE_RELSEG, ...)`), triggered by `Event(1)`.
 * - `maxsegs`: idle segment, triggered by `Event(2)`.
 *
 * @note Uses C++11 `std::atomic` for SPSC thread safety between Event() and Update()
 *       (safe on ARM64 / weak memory models). Non-copyable.
 */
class Envelope
{
public:
	/**
	 * @brief Creates a multi-segment envelope generator.
	 * @param[in] tmax    Maximum segment time constant in samples.
	 * @param[in] tmin    Minimum segment time constant in samples (default: `1.0f`).
	 * @param[in] maxsegs Maximum number of segments (default: `16`).
	 */
	Envelope(		float tmax,
					float tmin=1.0f,
					int maxsegs=16	);
	/** @brief Destroys the envelope generator and frees segment arrays. */
	~Envelope();
	/**
	 * @brief Sets a global or segment-specific envelope parameter.
	 * @param[in] pid     Parameter ID (`ENVELOPE_LMOD`, `ENVELOPE_RELSEG`, `ENVELOPE_TIME`,
	 *                    `ENVELOPE_TMOD`, `ENVELOPE_LEVEL`, `ENVELOPE_STYPE`, or `ENVELOPE_NEXTS`).
	 * @param[in] value   Parameter value (see the corresponding `ENVELOPE_*` constant for range/curve).
	 * @param[in] segment Target segment index (ignored for global parameters; default: `0`).
	 */
	void SetParam(	int pid,
					float value,
					int segment=0	);
	/**
	 * @brief Configures a standard preset envelope topology.
	 * @param[in] pno Preset ID (`ENVELOPE_P_ADSR` or `ENVELOPE_P_ABDSR`).
	 */
	void Preset(	int pno			);
	/**
	 * @brief Triggers an envelope state transition.
	 * @param[in] id Event ID: `0` keydown (switch to segment 0), `1` keyup (switch to release segment),
	 *               `2` idle (switch to idle segment `maxsegs`).
	 */
	void Event(		int id			);
	/**
	 * @brief Generates envelope control samples.
	 * @param[out] out    Control output buffer `out[0..values-1]`.
	 * @param[in]  values Number of control values to generate.
	 * @param[in]  tmod   Exponential time modulation input in `-1.0f..1.0f` (default: `0`).
	 * @param[in]  lmod   Linear level modulation input in `0..1.0f` (default: `0`).
	 * @note Anti-denormal scheme truncates output values with `|value| < 5e-11` to zero.
	 */
	void Update(	float* out,
					int values,
					float tmod=0,
					float lmod=0	);
private:
	float tscl1,tscl2;					// time scale factors
	int relseg;							// release segment index
	int idleseg;						// idle segment index
	int* type;							// segment data: type
	int* nextsgm;						// .. index of next segment
	float* endlevel;					// .. end level
	float* time;						// .. time constant
	float* timemodint;					// .. time modulation intensity		
	float levelmodint;					// global level modulation intensity
	std::atomic<int> event;				// most recent event
	int evcnt2;							// event counter (reader)
	std::atomic<int> evcnt1;			// event counter (writer)
	int sgm;							// current segment index
	int cnt;							// segment countdown counter
	float cout;							// current output value
	float a,b,c,x,dx;					// iteration variables								
	void SetSegment(int newseg,			// new segment auxiliary method	
					float startlevel,	
					float tmod,
					float lmod		);
	Envelope& operator = (const Envelope& src);
	Envelope(const Envelope& src);	
};

/**
 * @brief Smoothly controlled amplifier with selectable control law (linear, square, quartic).
 */
class Amp
{
public:
	/** @brief Creates a controlled amplifier. */
	Amp();
	/**
	 * @brief Sets the amplitude control characteristic.
	 * @param[in] curve Control law: `0` linear, `1` square, `2` quartic.
	 */
	void SetType(	int curve		);
	/**
	 * @brief Scales audio data in place with smooth gain interpolation.
	 * @param[in,out] data    Audio buffer `data[0..samples-1]`.
	 * @param[in]     samples Number of samples to process.
	 * @param[in]     invsmp  Reciprocal block length `1.0f / (float)samples`.
	 * @param[in]     amp     Amplitude control in `0..1.0f`.
	 * @note Anti-denormal scheme adds output noise spectrally concentrated at `0` and `fs/2` (amplitude ~`1e-15`).
	 */
	void Update(	float* data,
					int samples,
					float invsmp,
					float amp		);
private:
	int ccurve,ncurve,adidx;						
	float a;
	float adtab[16];
};

/**
 * @brief Second-order Chamberlin multimode filter (linear and virtual-analog nonlinear variants).
 *
 * Control characteristics: `freq` exponential, `res` reciprocal.
 * Modes: lowpass (12 dB/oct), bandpass (6 dB/oct), highpass (12 dB/oct), peaking, notch, bypass.
 * - Linear Update(): transparent with `0 dB` gain at `res = 0, freq = 1, type = 0`.
 * - Nonlinear UpdateCmp(): amplitude compression and resonance up to self-oscillation,
 *   approximate low-level gain `-6 dB` at `res = 0, freq = 1, type = 0`.
 */
class ChambFilter
{
public:
	/**
	 * @brief Creates a second-order multimode filter.
	 * @param[in] smprate Sample rate in Hz (`> 0`).
	 * @param[in] fmin    Minimum cutoff/center frequency in Hz (default: `5.0f`).
	 * @note Constructing the first instance takes extra time to initialize a shared anti-denormal table.
	 */
	ChambFilter(	float smprate,
					float fmin=5.0f	);
	/** @brief Copies a Chamberlin filter, preserving state and incrementing the shared table reference count. */
	ChambFilter(const ChambFilter& src);
	/** @brief Assigns a Chamberlin filter's parameters and state. */
	ChambFilter& operator = (const ChambFilter& src) = default;
	/** @brief Destroys the filter (releases the shared table when the last instance is destroyed). */
	~ChambFilter();
	/**
	 * @brief Sets the filter mode.
	 * @param[in] type Mode: `0` lowpass, `1` bandpass, `2` highpass, `3` peaking, `4` notch, other bypass.
	 */
	void SetType(	int type		);
	/**
	 * @brief Linear filter audio and control update.
	 * @param[in,out] data    Audio buffer `data[0..samples-1]`.
	 * @param[in]     samples Number of samples to process.
	 * @param[in]     invsmp  Reciprocal block length `1.0f / (float)samples`.
	 * @param[in]     freq    Exponential cutoff/center frequency control in `0` (`fmin`) .. `1.0f` (`0.42 * smprate`).
	 * @param[in]     res     Reciprocal resonance control in `0` (minimum) .. `1.0f` (maximum).
	 * @note Anti-denormal scheme adds ~`3e-15` pink noise referenced to the input.
	 */
	void Update(	float* data,
					int samples,
					float invsmp,
					float freq,
					float res		);
	/**
	 * @brief Virtual-analog nonlinear filter update with amplitude compression and self-oscillation.
	 * @param[in,out] data    Audio buffer `data[0..samples-1]`.
	 * @param[in]     samples Number of samples to process.
	 * @param[in]     invsmp  Reciprocal block length `1.0f / (float)samples`.
	 * @param[in]     freq    Exponential cutoff/center frequency control in `0` (`fmin`) .. `1.0f` (`0.42 * smprate`).
	 * @param[in]     res     Reciprocal resonance control in `0` (minimum) .. `1.0f` (self-oscillation).
	 * @note Cascade linear Update() stages (total Q limited to ~5) followed by UpdateCmp() as the final
	 *       stage to build higher-order virtual-analog filters with minimal aliasing.
	 *       Anti-denormal scheme adds ~`3e-15` pink noise referenced to the input.
	 */
	void UpdateCmp(	float* data,
					int samples,
					float invsmp,
					float freq,
					float res		);
private:
	static int instances;				// number of object instances
	static float* tab;					// anti-denormal pink noise table
	int adidx;							// anti-denormal table index
	float a,b,lim,d,fc,fscl1,fscl2;
	int ftype;
};

/**
 * @brief Virtual-analog Moog 4-pole ladder lowpass filter.
 *
 * Key features: low-alias wideband nonlinearity, amplitude compression, resonance up to
 * self-oscillation with precise tuning, and improved passband gain evolution with increasing resonance.
 * Control characteristics: `freq` exponential, `res` reciprocal.
 * Approximate low-level gain at `res = 0, freq = 1`: `-6 dB` (nearly transparent).
 */
class MoogFilter
{
public:
	/**
	 * @brief Creates a virtual-analog Moog lowpass filter.
	 * @param[in] smprate Sample rate in Hz (`> 0`).
	 * @param[in] fmin    Minimum cutoff frequency in Hz (default: `5.0f`).
	 * @note Constructing the first instance takes extra time to initialize a shared anti-denormal table.
	 */
	MoogFilter(		float smprate,
					float fmin=5.0f	);
	/** @brief Copies a Moog filter, preserving state and incrementing the shared table reference count. */
	MoogFilter(const MoogFilter& src);
	/** @brief Assigns a Moog filter's parameters and state. */
	MoogFilter& operator = (const MoogFilter& src) = default;
	/** @brief Destroys the filter (releases the shared table when the last instance is destroyed). */
	~MoogFilter();
	/**
	 * @brief Audio and control update.
	 * @param[in,out] data    Audio buffer `data[0..samples-1]` (nominal range `-1.0f..1.0f`).
	 * @param[in]     samples Number of samples to process.
	 * @param[in]     invsmp  Reciprocal block length `1.0f / (float)samples`.
	 * @param[in]     freq    Exponential cutoff frequency control in `0` (`fmin`) .. `1.0f` (`0.42 * smprate`).
	 * @param[in]     res     Reciprocal resonance control in `0` (minimum) .. `1.0f` (self-oscillation).
	 * @note Anti-denormal scheme adds ~`3e-15` pink noise referenced to the input.
	 */
	void Update(	float* data,
					int samples,
					float invsmp,
					float freq,
					float res		);
private:
	static int instances;				// number of object instances
	static float* tab;					// anti-denormal pink noise table
	int adidx;							// anti-denormal table index
	float s1,s2,s3,s4,s5,slim;			// filter states
	float s6,s7,s8;						// decimator states
	float fscl1,fscl2;					// frequency scale factors
	float fc;							// center frequency	control
	float dfc;							// c.f.c. increment
	float rc;							// resonance control
	float drc;							// r.c. increment
	float previn;						// previous scaled input value
};

/**
 * @brief Phase-modulation / FM oscillator supporting both modulator (`int*`) and carrier (`float*`) outputs.
 *
 * Control characteristics: `pitch` exponential, `amp` and `fbk` linear.
 * Phase modulation input maps `int(-2^31 .. 2^31-1)` to `phase(-pi .. pi)`.
 *
 * @note Uses C++11 `std::atomic` for SPSC thread safety between SetPhase() and UpdateMod()/UpdateCar()
 *       (safe on ARM64 / weak memory models). Non-copyable.
 */
class FMOsc
{
public:
	/**
	 * @brief Creates an FM oscillator.
	 * @param[in] maxpitch Maximum oscillator frequency in Hz.
	 * @param[in] minpitch Minimum oscillator frequency in Hz.
	 * @param[in] smprate  Sample rate in Hz (`> 0`).
	 * @note Constructing the first instance takes extra time to initialize a shared cosine table.
	 */
	FMOsc(			float maxpitch,
					float minpitch,
					float smprate	);
	/** @brief Destroys the oscillator (releases the shared table when the last instance is destroyed). */
	~FMOsc();
	/**
	 * @brief Sets the oscillator phase synchronously on the next update call.
	 * @param[in] phase Wave pointer position in `0` (start) .. `1.0f` (end).
	 */
	void SetPhase(	float phase		);
	/**
	 * @brief Modulator audio and control update producing wrapped integer phase-modulation output.
	 * @param[in,out] out     Phase modulation output `out[0..samples-1]` (`wrap_to_int(-2^35 .. 2^35-1)`);
	 *                        accumulated into existing contents when @p add is `true`.
	 * @param[in]     samples Number of samples to generate.
	 * @param[in]     invsmp  Reciprocal block length `1.0f / (float)samples`.
	 * @param[in]     pitch   Exponential pitch control in `0` (`minpitch`) .. `1.0f` (`maxpitch`).
	 * @param[in]     amp     Linear amplitude control in `0..1.0f`.
	 * @param[in]     fbk     Linear PM feedback control in `0` (none) .. `1.0f` (maximum stable without noise).
	 * @param[in]     pmod    Audio-rate phase modulation input `pmod[0..samples-1]` in `-2^31 (-pi) .. 2^31-1 (pi)`.
	 * @param[in]     add     If `true`, add output to @p out; if `false`, overwrite @p out (default: `false`).
	 */
	void UpdateMod(
					int* out,
					int samples,
					float invsmp,
					float pitch,
					float amp,
					float fbk,
					int* pmod,
					bool add=false);
	/**
	 * @brief Carrier audio and control update producing floating-point audio output.
	 * @param[in,out] out     Audio output `out[0..samples-1]` in `-1.0f..1.0f`;
	 *                        accumulated into existing contents when @p add is `true`.
	 * @param[in]     samples Number of samples to generate.
	 * @param[in]     invsmp  Reciprocal block length `1.0f / (float)samples`.
	 * @param[in]     pitch   Exponential pitch control in `0` (`minpitch`) .. `1.0f` (`maxpitch`).
	 * @param[in]     amp     Linear amplitude control in `0..1.0f`.
	 * @param[in]     fbk     Linear PM feedback control in `0` (none) .. `1.0f` (maximum stable without noise).
	 * @param[in]     pmod    Audio-rate phase modulation input `pmod[0..samples-1]` in `-2^31 (-pi) .. 2^31-1 (pi)`.
	 * @param[in]     add     If `true`, add output to @p out; if `false`, overwrite @p out (default: `false`).
	 */
	void UpdateCar(
					float* out,
					int samples,
					float invsmp,
					float pitch,
					float amp,
					float fbk,
					int* pmod,
					bool add=false);
private:
	static int instances;				// number of object instances
	static short int* tab;				// half period cosine table
	int phi;							// phase accumulator
	int dphi;							// phase increment
	int ampl;							// amplitude (modulator output)
	int fb;								// PM feedback intensity
	int tval;							// last cosine table value
	int pccnt2;							// SetPhase aux variable
	std::atomic<int> nphi;				// SetPhase target phase
	std::atomic<int> pccnt1;			// SetPhase sync counter
	float pconv;						// pitch conversion factor
	float pmin;							// minimum pitch
	float fampl;						// amplitude (carrier output)
};

/**
 * @brief Band-limited virtual-analog sawtooth and pulse oscillator.
 *
 * Control characteristics: `pitch` exponential, `pwidth` linear.
 * Phase modulation input maps `int(-2^31 .. 2^31-1)` to `phase(-pi .. pi)`.
 *
 * @note Uses C++11 `std::atomic` for SPSC thread safety between SetPhase() and Update()
 *       (safe on ARM64 / weak memory models). Non-copyable.
 */
class VAOsc
{
public:
	/**
	 * @brief Creates a virtual-analog oscillator.
	 * @param[in] maxpitch Maximum oscillator frequency in Hz.
	 * @param[in] minpitch Minimum oscillator frequency in Hz.
	 * @param[in] smprate  Sample rate in Hz (`> 0`).
	 * @note Constructing the first instance takes extra time to initialize a shared transition table.
	 */
	VAOsc(			float maxpitch,
					float minpitch,
					float smprate	);
	/** @brief Destroys the oscillator (releases the shared table when the last instance is destroyed). */
	~VAOsc();
	/**
	 * @brief Selects the waveform shape.
	 * @param[in] shape Waveform: `0` sawtooth, `1` pulse.
	 */
	void SetShape(	int shape		);
	/**
	 * @brief Sets the oscillator phase synchronously on the next Update() call.
	 * @param[in] phase Wave pointer position in `0` (start) .. `1.0f` (end).
	 */
	void SetPhase(	float phase		);
	/**
	 * @brief Audio and control update.
	 * @param[out] out     Audio output `out[0..samples-1]`.
	 * @param[in]  samples Number of samples to generate.
	 * @param[in]  invsmp  Reciprocal block length `1.0f / (float)samples`.
	 * @param[in]  pitch   Exponential pitch control in `0` (`minpitch`) .. `1.0f` (`maxpitch`).
	 * @param[in]  pwidth  Linear pulse width control in `0` (0%) .. `1.0f` (100%) (pulse shape only).
	 * @param[in]  pmod    Audio-rate phase modulation input `pmod[0..samples-1]` in `-2^31 (-pi) .. 2^31-1 (pi)`.
	 */
	void Update(	float* out,
					int samples,
					float invsmp,
					float pitch,
					float pwidth,
					int* pmod		);
private:
	static int instances;				// number of object instances
	static float* tab;					// zero crossing half segment
	int phi;							// phase accumulator
	int dphi;							// phase increment
	int invf;							// frequency complement
	int pw;								// pulse width
	int pccnt2;							// SetPhase aux variable
	std::atomic<int> nphi;				// SetPhase target phase
	std::atomic<int> pccnt1;			// SetPhase sync counter
	float prevout;						// previous output value
	float pconv;						// pitch conversion factor
	float pmin;							// minimum pitch
	int shp;							// wave shape
};

/**
 * @brief Naive (non-band-limited) sawtooth oscillator intended as a building block for LFOs and complex oscillators.
 *
 * Control characteristic: `pitch` exponential.
 * Phase modulation input maps `int(-2^31 .. 2^31-1)` to `phase(-pi .. pi)`.
 * Enters dedicated LFO mode when `maxpitch < 0.0019 * smprate`, supporting `minpitch` down to `1e-7 * smprate`.
 *
 * @note Uses C++11 `std::atomic` for SPSC thread safety between SetPhase() and Update()
 *       (safe on ARM64 / weak memory models). Non-copyable.
 */
class RawSawOsc
{
public:
	/**
	 * @brief Creates a raw sawtooth / LFO oscillator.
	 * @param[in] maxpitch Maximum oscillator frequency in Hz.
	 * @param[in] minpitch Minimum oscillator frequency in Hz.
	 * @param[in] smprate  Sample rate in Hz (`> 0`).
	 */
	RawSawOsc(		float maxpitch,
					float minpitch,
					float smprate	);
	/**
	 * @brief Sets the oscillator phase synchronously on the next Update() call.
	 * @param[in] phase Wave pointer position in `0` (start) .. `1.0f` (end).
	 */
	void SetPhase(	float phase		);
	/**
	 * @brief Audio and control update.
	 * @param[out] out     Audio output `out[0..samples-1]`.
	 * @param[in]  samples Number of samples to generate.
	 * @param[in]  invsmp  Reciprocal block length `1.0f / (float)samples`.
	 * @param[in]  pitch   Exponential pitch control in `0` (`minpitch`) .. `1.0f` (`maxpitch`).
	 * @param[in]  pmod    Audio-rate phase modulation input `pmod[0..samples-1]` in `-2^31 (-pi) .. 2^31-1 (pi)`.
	 */
	void Update(	float* out,
					int samples,
					float invsmp,
					float pitch,
					int* pmod		);
private:
	int phi;							// phase accumulator
	int dphi;							// phase increment
	int pccnt2;							// SetPhase aux variable
	std::atomic<int> nphi;				// SetPhase target phase
	std::atomic<int> pccnt1;			// SetPhase sync counter
	int mode;							// mode (0:audio, 1:LFO)
	float pconv;						// pitch conversion factor
	float pmin;							// minimum pitch
};

/**
 * @brief Converts a floating-point audio signal (`-1..1`) into an integer phase-modulation signal.
 *
 * Filters input through a 1st-order lowpass with an additional zero at `fs/2` and converts
 * nominal `-1..1` input to `wrap_to_int(-2^34 .. 2^34)` (up to `+/- 4` periods of modulation depth
 * when driving oscillators that map `2^31` to `pi`).
 */
class AudioToPM
{
public:
	/**
	 * @brief Creates an audio-to-PM converter.
	 * @param[in] smprate Sample rate in Hz (`> 0`).
	 * @param[in] fc      Input lowpass cutoff frequency in Hz (default: `400.0f`).
	 */
	AudioToPM(	float smprate,
				float fc=400.0f	);
	/**
	 * @brief Converts audio input to integer phase-modulation output.
	 * @param[in]  in      Audio input `in[0..samples-1]` (nominal range `-1.0f..1.0f`).
	 * @param[out] out     Wrapped integer phase-modulation output `out[0..samples-1]`.
	 * @param[in]  samples Number of samples to process.
	 * @param[in]  invsmp  Reciprocal block length `1.0f / (float)samples`.
	 * @param[in]  modint  Modulation intensity in `0..1.0f`.
	 */
	void Update(float* in,
				int* out,
				int samples,
				float invsmp,
				float modint	);
private:
	float pmi,s1,c1,c2;
};

/**
 * @brief Hilbert transformer generating two orthogonal (90-degree quadrature) output signals.
 *
 * Maximum phase error is `0.017` degrees (`0.0003` rad) across `0.00015 .. 0.49985 * fs`.
 */
class Hilbert
{
public:
	/** @brief Creates a Hilbert transformer. */
	Hilbert();
	/**
	 * @brief Computes two quadrature phase-shifted outputs from @p in.
	 * @param[in]  in      Audio input `in[0..samples-1]`.
	 * @param[out] out1    Phase-shifted output `out1[0..samples-1]`.
	 * @param[out] out2    Phase-shifted output `out2[0..samples-1]` leading @p out1 by 90 degrees.
	 * @param[in]  samples Number of samples to process.
	 * @note Anti-denormal scheme adds output noise spectrally concentrated at `0` and `fs/2` (amplitude ~`1e-15`).
	 */
	void Update(float* in,
				float* out1,
				float* out2,
				int samples	);
private:
	float s[33];
	int adidx;
	float adtab[16];
};

/**
 * @brief First-order lowpass filter with exponential cutoff frequency control.
 */
class Lowpass1
{
public:
	/**
	 * @brief Creates a 1st-order lowpass filter.
	 * @param[in] smprate Sample rate in Hz (`> 0`).
	 * @param[in] fmin    Minimum -3 dB cutoff frequency in Hz (default: `5.0f`).
	 */
	Lowpass1(	float smprate,
				float fmin=5.0f	);
	/**
	 * @brief Filters audio data in place.
	 * @param[in,out] data    Audio buffer `data[0..samples-1]`.
	 * @param[in]     samples Number of samples to process.
	 * @param[in]     invsmp  Reciprocal block length `1.0f / (float)samples`.
	 * @param[in]     freq    Exponential cutoff frequency control warped to infinity at top range:
	 *                        `0` (`fmin`) .. `1.0f` (infinity).
	 * @note Anti-denormal scheme adds output noise spectrally concentrated at `0` and `fs/2` (amplitude ~`1e-15`).
	 */
	void Update(float* data,
				int samples,
				float invsmp,
				float freq		);
private:
	float s,fc,fscl1,fscl2;
	int adidx;
	float adtab[16];
};

/**
 * @brief First-order highpass filter with exponential cutoff frequency control.
 */
class Highpass1
{
public:
	/**
	 * @brief Creates a 1st-order highpass filter.
	 * @param[in] smprate Sample rate in Hz (`> 0`).
	 * @param[in] fmin    Minimum -3 dB cutoff frequency in Hz (default: `5.0f`).
	 */
	Highpass1(	float smprate,
				float fmin=5.0f	);
	/**
	 * @brief Filters audio data in place.
	 * @param[in,out] data    Audio buffer `data[0..samples-1]`.
	 * @param[in]     samples Number of samples to process.
	 * @param[in]     invsmp  Reciprocal block length `1.0f / (float)samples`.
	 * @param[in]     freq    Exponential cutoff frequency control warped to infinity at top range:
	 *                        `0` (`fmin`) .. `1.0f` (infinity).
	 * @note Anti-denormal scheme adds output noise spectrally concentrated at `0` and `fs/2` (amplitude ~`1e-15`).
	 */
	void Update(float* data,
				int samples,
				float invsmp,
				float freq		);
private:
	float s,fc,fscl1,fscl2;
	int adidx;
	float adtab[16];
};

}	// end library specific namespace

#endif

