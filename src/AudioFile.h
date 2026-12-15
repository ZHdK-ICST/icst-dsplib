/**
 * @file AudioFile.h
 * @brief Audio buffer container and file I/O (WAVE, AIFF/AIFFC, RAW).
 *
 * This code is part of the ICST DSP Library. It is released under the
 * 2-clause BSD license.
 * Copyright (c) 2008-2010, Zurich University of the Arts, Beat Frei.
 * Copyright (c) 2011-2026, Zurich University of the Arts, Stefano Papetti.
 * All rights reserved.
 */

#ifndef _ICST_DSPLIB_AUDIOFILE_INCLUDED
#define _ICST_DSPLIB_AUDIOFILE_INCLUDED

#include <atomic>

namespace icstdsp {		// begin library specific namespace

/** @name AudioFile error codes
 *  Return codes used by AudioFile::Create(), AudioFile::Load(), AudioFile::LoadRaw(),
 *  AudioFile::SaveWave(), and AudioFile::AppendWave() (@c 0 indicates success).
 *  @{
 */
const int NOFILE	= -1;				///< File not found.
const int CORRUPT	= -2;				///< File is corrupt.
const int ERRREAD	= -3;				///< Read file error.
const int UNSAVED	= -4;				///< Could not write to file at all.
const int INCOMPLETE = -5;				///< Could write only a part of the file.
const int FMTERR	= -6;				///< Not a WAVE or AIFF format.
const int NOSUPPORT	= -7;				///< Unsupported data format.
const int MISMATCH	= -8;				///< Properties do not match existing file.
const int NODATA	= -9;				///< Audio buffer is empty.
const int NOMEMORY	= -10;				///< Out of audio data memory.
const int NOMEMDEL	= -11;				///< Out of memory; existing audio buffer deleted.
/** @} */

/** @name WAVE_FORMAT_EXTENSIBLE speaker position flags
 *  Combine any of these bitmask flags to assign channels to speakers;
 *  use @c 0 for undefined speaker arrangements.
 *  @{
 */
const unsigned int SPK_FRONT_LEFT = 0x1;	
const unsigned int SPK_FRONT_RIGHT = 0x2;	
const unsigned int SPK_FRONT_CENTER = 0x4; 
const unsigned int SPK_LOW_FREQUENCY = 0x8; 
const unsigned int SPK_BACK_LEFT = 0x10;
const unsigned int SPK_BACK_RIGHT = 0x20;
const unsigned int SPK_FRONT_LEFT_OF_CENTER = 0x40;
const unsigned int SPK_FRONT_RIGHT_OF_CENTER = 0x80;
const unsigned int SPK_BACK_CENTER = 0x100;
const unsigned int SPK_SIDE_LEFT = 0x200;
const unsigned int SPK_SIDE_RIGHT = 0x400;
const unsigned int SPK_TOP_CENTER = 0x800;
const unsigned int SPK_TOP_FRONT_LEFT = 0x1000;
const unsigned int SPK_TOP_FRONT_CENTER = 0x2000;
const unsigned int SPK_TOP_FRONT_RIGHT = 0x4000;
const unsigned int SPK_TOP_BACK_LEFT = 0x8000;
const unsigned int SPK_TOP_BACK_CENTER = 0x10000;
const unsigned int SPK_TOP_BACK_RIGHT = 0x20000;
/** @} */

/**
 * @brief Encapsulates a multi-channel @c float audio buffer (nominal range -1.0f..1.0f) and provides file I/O.
 *
 * Supported formats:
 * - **Read:** WAVE (PCM8/16/24/32, FLOAT32, standard and @c WAVE_FORMAT_EXTENSIBLE),
 *   AIFF (PCM8/16/24/32), AIFFC (PCM8/16/24/32, FLOAT32),
 *   RAW (PCM8 signed/unsigned, PCM16/24/32, FLOAT32, big and little endian).
 * - **Write:** WAVE (standard: PCM16; @c WAVE_FORMAT_EXTENSIBLE: PCM16/24, FLOAT32).
 * - **Append:** WAVE (PCM16/24, FLOAT32, standard and @c WAVE_FORMAT_EXTENSIBLE).
 *
 * If a file with a supported write format is loaded and the audio buffer remains unchanged,
 * SaveWave() and AppendWave() create an exact copy of the original audio data.
 * If the buffer value range exceeds @c 1.0f, the data is normalized before writing.
 *
 * @note Single-producer/single-consumer buffer access from a second thread is supported via
 *       GetSafePt() with @p lock = @c true using @c std::atomic synchronization (safe on ARM64
 *       and other weak memory-ordering architectures). Arbitrary concurrent multi-writer access
 *       requires external synchronization.
 * @note AudioFile is non-copyable.
 */
class AudioFile
{
public:
	/** @brief Constructs an empty AudioFile object. */
	AudioFile();
	/** @brief Destroys the AudioFile object and frees the internal audio buffer. */
	~AudioFile();

	/**
	 * @brief Creates a new zero-initialized audio buffer with the specified properties.
	 * @param[in] nsize       Size in frames (samples per channel).
	 * @param[in] nchannels   Number of channels.
	 * @param[in] nresolution Bit resolution (e.g., 16, 24, 32).
	 * @param[in] nrate       Sample rate in Hz.
	 * @param[in] nspkpos     Speaker position bitmask (see @c SPK_* flags, @c 0 if undefined).
	 * @return @c 0 on success, or a negative AudioFile error code.
	 */
	int Create(
		unsigned int nsize=0,
		unsigned int nchannels=1,
		unsigned int nresolution=16,
		unsigned int nrate=44100,
		unsigned int nspkpos=0 );

	/**
	 * @brief Loads an audio file, determining the container/format automatically.
	 * @param[in] filename Full path name including extension.
	 * @param[in] offset   Frame offset for reading audio data.
	 * @param[in] frames   Number of frames to read (@c 0 reads all available frames).
	 * @param[in] nodata   If @c true, read file properties only (any existing audio buffer is deleted).
	 * @return @c 0 on success, or a negative AudioFile error code.
	 * @note A frame comprises one sample per channel.
	 */
	int Load(	const char *filename,
				unsigned int offset=0,
				unsigned int frames=0,
				bool nodata=false );

	/**
	 * @brief Loads a headerless RAW audio file using explicitly specified format parameters.
	 * @param[in] filename    Full path name including extension.
	 * @param[in] offset      Frame offset for reading audio data.
	 * @param[in] frames      Number of frames to read (@c 0 reads all available frames).
	 * @param[in] nchannels   Number of channels.
	 * @param[in] nresolution Bit resolution:
	 *                        - 1..8: PCM8 signed (@p format = @c false) or unsigned (@p format = @c true)
	 *                        - 9..16: PCM16
	 *                        - 17..24: PCM24
	 *                        - >24: PCM32 (@p format = @c false) or FLOAT32 (@p format = @c true)
	 * @param[in] nrate       Sample rate in Hz.
	 * @param[in] nspkpos     Speaker position bitmask (see @c SPK_* flags).
	 * @param[in] format      Format selector for 8-bit and >24-bit resolutions (see @p nresolution).
	 * @param[in] bigendian   If @c true, interpret sample bytes as big-endian.
	 * @return @c 0 on success, or a negative AudioFile error code.
	 * @note A frame comprises one sample per channel. LoadRaw() has not been exhaustively tested.
	 */
	int LoadRaw(
		const char *filename,
		unsigned int offset=0,
		unsigned int frames=0,
		unsigned int nchannels=1,
		unsigned int nresolution=16,
		unsigned int nrate=44100,
		unsigned int nspkpos=0,
		bool format=false,
		bool bigendian=false );

	/**
	 * @brief Saves the current audio buffer as a WAVE file.
	 * @param[in] filename Full path name including extension.
	 * @return @c 0 on success, or a negative AudioFile error code.
	 * @note 16-bit audio is saved as @c WAVE_FORMAT_EXTENSIBLE if channels > 2.
	 */
	int SaveWave(const char *filename);

	/**
	 * @brief Appends the current audio buffer to an existing WAVE file with matching properties.
	 * @param[in] filename Full path name including extension.
	 * @return @c 0 on success, or a negative AudioFile error code (e.g., @c MISMATCH).
	 */
	int AppendWave(const char *filename);

	/** @brief Returns the buffer size in frames (samples per channel). */
	unsigned int GetSize();
	/** @brief Returns the sample rate in Hz. */
	unsigned int GetRate();
	/** @brief Returns the number of channels. */
	unsigned int GetChannels();
	/** @brief Returns the sample resolution in bits. */
	unsigned int GetResolution();
	/** @brief Returns the speaker position bitmask (see @c SPK_* flags). */
	unsigned int GetSpkPos();

	/**
	 * @brief Returns a pointer to a channel's audio data buffer, optionally locking against reallocation.
	 * @param[in] channel Channel index in @c 0..GetChannels()-1.
	 * @param[in] lock    If @c true and the returned pointer is non-null, the buffer pointer and
	 *                    properties remain unchanged until the next call with @p lock = @c false;
	 *                    concurrent Create()/Load()/LoadRaw() calls spin-wait while locked.
	 * @return Pointer to @c GetSize() floats for @p channel, or @c NULL if unavailable/out of range.
	 */
	float* GetSafePt(
		unsigned int channel=0,
		bool lock=false	);
private:								//*** see AudioFile.cpp for details	***	
	FILE* file;									
	float* audio;						
	std::atomic<bool> safe;
	std::atomic<bool> locked;
	unsigned int size;  				
	unsigned int rate;  				
	unsigned int spkpos;  				
	unsigned short resolution;  		
	unsigned short channels;  											
	void rev(unsigned int &x);			
	void rev(unsigned short &x);
	float getmaxabs();
	int LoadWave(unsigned int offset, unsigned int frames, bool nodata);		
	int LoadAiff(unsigned int offset, unsigned int frames, bool nodata);				
	double ReadExtFloat();
	bool GotoChunk(unsigned int tag, bool bigendian);
	AudioFile& operator = (const AudioFile& src);
	AudioFile(const AudioFile& src);
};

}	// end library specific namespace

#endif

