// test_MoogFilt~.cpp : test external based on ICST DSP lib and flext

//use the ICST DSP library
#include "Common.h"	// always include this
#include "AudioSynth.h"

using namespace icstdsp;

#include <flext.h>

// check for appropriate flext version
#if !defined(FLEXT_VERSION) || (FLEXT_VERSION < 501)
#error You need at least flext version 0.5.1
#endif

#define external_name "icst_moogfilt~\0"



// A flext dsp external ("tilde object") inherits from the class flext_dsp
class icst_moogfilt: 
	public flext_dsp	/* N.B. */
{	
	FLEXT_HEADER(icst_moogfilt, flext_dsp)

	public:
		icst_moogfilt(float mfreq);	// CONSTRUCTOR
		~icst_moogfilt();	// DESTRUCTOR
		
	protected:
		float samprate;
		static const int bufsize = 1; //process sample-by-sample. i.e. no additional buffering other than Pd/Max's internal one
		float invbufsize;

		MoogFilter* pMFilt; //pointer to MoogFilter class

	//METHODS PROTOTYPES
		// here we declare the virtual DSP function
		virtual void m_signal(int n, float *const *in, float *const *out);	/* polymorphism */

	//private:
		//static void setup(t_classid c);
		//not used 

	// for every registered method a callback has to be declared
	//not used

}; // end of class declaration for icst_moogfilt


FLEXT_NEW_DSP_1("icst_moogfilt~ moogfilt~", icst_moogfilt,float) //two alias names


/**** DEFINITIONS ****/

//// ---- SETUP ----
//void icst_moogfilt::setup(t_classid c)
//{
//// --- set up methods (class scope) ---
//// not used: would need FLEXT_HEADER_S
//}


// ---- CONSTRUCTOR ----
icst_moogfilt::icst_moogfilt(float mfreq)
{
	//external description
	post("\nLoaded ICST external:");
	post("   %s: Low-pass filter (Moog type)", external_name);

	invbufsize = 1./bufsize;

	samprate = Samplerate();	//Reads host's sample rate but doesn't follow it
								//-> the external needs to be re-created if sample rate changes during the session

	pMFilt = new MoogFilter(samprate, mfreq); //create and initialize a MoogFilter
															// 1st creation argument is the minimum center frequency (Hz)
	post("%s: Minimum frequency: %f Hz", external_name, mfreq);
	
	// The constructor of your class is responsible for
	// setting up inlets and outlets and for registering
	// inlet-methods:
	// The descriptions of the inlets and outlets are output				/* N.B. */
	// via the Max/MSP assist method (when mousing over them in edit mode).
	// PD will hopefully provide such a feature as well soon
	AddInSignal("signal: audio input");	// 1 float in (1st inlet) //floats are translated to signals
	AddInSignal("signal: frequency");	// 1 float in (2nd inlet)
	AddInSignal("signal: resonance");	// 1 float in (3th inlet)

	AddOutSignal("signal: filtered audio");

	//** Below are explicit calls to METHODS for initializing the just created objects **/
	//not used
	
	//post("%s: External initialization completed.", external_name);
	
} // end of CONSTRUCTOR


// ---- DESTRUCTOR ----
icst_moogfilt::~icst_moogfilt()
{
	if (pMFilt) delete pMFilt;
}


//**** METHOD-SPACE ****/
//not used


// ---- DSP FUNCTION ----
// 
// int n: length of signal vector. Loop over this for your signal processing.
// float *const *in, float *const *out: 
//          These are arrays of the signals in the objects signal inlets rsp.
//          oulets. We come to that later inside the function.

void icst_moogfilt::m_signal(int n, float* const* in, float* const* out)
{
	const float* ins0 = in[0];	// Input audio signal
	const float* ins1 = in[1];	// Filter frequency
	const float* ins2 = in[2];	// Filter resonance

	float* outs = out[0];	// Filtered signal

	float* audioinout;
	float freq, res;

	// We are now ready for the main signal loop
	while (n--) {
		audioinout = (float*)ins0++; //copying to cast to compatible type (removing const)

		freq = *ins1++;
		res = *ins2++;

		if (freq != 0) //actual filtering, otherwise bypass the filter
			//TODO let the user choose among UpdateCmp() and Update()
			pMFilt->Update(audioinout, bufsize, invbufsize, freq, res); //takes audioinout as input and returns filtered data in audioinout as well

		*outs++ = *audioinout;
	}	//end while loop
}  // end m_signal
