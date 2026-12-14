// test_f0Detect~.cpp : test external based on ICST DSP lib and flext

//use the ICST DSP library
#include "Common.h"	// always include this
#include "AudioAnalysis.h"

using namespace icstdsp;

#include <flext.h>

// check for appropriate flext version
#if !defined(FLEXT_VERSION) || (FLEXT_VERSION < 501)
#error You need at least flext version 0.5.1
#endif

#define external_name "icst_f0~\0"


// A flext dsp external ("tilde object") inherits from the class flext_dsp
class icst_f0: 
	public flext_dsp	/* N.B. */
{	
	FLEXT_HEADER(icst_f0, flext_dsp)

	public:
		icst_f0(int type, int bufsize);	// CONSTRUCTOR
		~icst_f0();	// DESTRUCTOR
		
	protected:
		float samprate;

		int type; //detection algorithm
		int bufsize; //buffer size
		int bufind; //buffer index

		float* buffer;

	//METHODS PROTOTYPES
		// here we declare the virtual DSP function
		virtual void m_signal(int n, float *const *in, float *const *out);	/* polymorphism */

	//private:
		//static void setup(t_classid c);
		//not used 

	// for every registered method a callback has to be declared
	//not used

}; // end of class declaration for icst_f0


FLEXT_NEW_DSP_2("icst_f0~", icst_f0, int, int)


/**** DEFINITIONS ****/

//// ---- SETUP ----
//void icst_f0::setup(t_classid c)
//{
//// --- set up methods (class scope) ---
//// not used: would need FLEXT_HEADER_S
//}


// ---- CONSTRUCTOR ----
icst_f0::icst_f0(int algtype, int bsize)
{
	//external description
	post("\nLoaded ICST external:");
	post("   %s: F0 detection", external_name);
	post("   %s: args: detection algoritm (int 0-3); buffersize (int >= %d)", external_name, Blocksize());

	samprate = Samplerate();	//Reads host's sample rate but doesn't follow it
								//-> the external needs to be re-created if sample rate changes during the session

	switch(algtype) {
		case 0:	//McLeod/Wyvill (intended for musical applications)
			post("%s: Detection algorithm: McLeod/Wyvill ", external_name);
			break;
		case 1:	//Cauchy-Schwarz inequality (mathematical fundamental)
			post("%s: Detection algorithm: Cauchy-Schwarz inequality", external_name);
			break;
		case 2:	//biased Cauchy-Schwarz inequality
			post("%s: Detection algorithm: biased Cauchy-Schwarz inequality", external_name);
			break;
		case 3:	//YIN (optimized for speech)
			post("%s: Detection algorithm: YIN", external_name);
			break;
		default:
			post("%s: Invalid type", external_name); //internally default to YIN
	}
	type = algtype;

	if (bsize < Blocksize()){
		bufsize = Blocksize();
		post("%s: Buffer size too small! Must be >= %d", external_name, Blocksize());
	}
	else 
		bufsize = bsize;
	post("%s: Buffer size = %d samples = %f ms", external_name, bufsize, bufsize/samprate*1000);
	
	buffer = new float[bufsize];
	if (!buffer) error("%s: Out of memory!", external_name);

	for (int i=0; i<bufsize; i++)
		buffer[i] = 0.;    // Initialize all elements to zero.

	// The constructor of your class is responsible for
	// setting up inlets and outlets and for registering
	// inlet-methods:
	// The descriptions of the inlets and outlets are output				/* N.B. */
	// via the Max/MSP assist method (when mousing over them in edit mode).
	// PD will hopefully provide such a feature as well soon
	AddInSignal("signal: audio input");	// 1 float in (1st inlet) //floats are translated to signals

	//audio_version AddOutSignal("signal: detected F0");
	AddOutFloat("float: detected F0");
	AddOutFloat("float: measure of tonality (0=noise .. 1=pure tone)");

	//** Below are explicit calls to METHODS for initializing the just created objects **/
	//not used

	//post("%s: External initialization completed.", external_name);
	
} // end of CONSTRUCTOR


// ---- DESTRUCTOR ----
icst_f0::~icst_f0()
{
	if (buffer) delete []buffer;
}


//**** METHOD-SPACE ****/
//not used


// ---- DSP FUNCTION ----
// 
// int n: length of signal vector. Loop over this for your signal processing.
// float *const *in, float *const *out: 
//          These are arrays of the signals in the objects signal inlets rsp.
//          oulets. We come to that later inside the function.

void icst_f0::m_signal(int n, float* const* in, float* const* out)
{
	const float* input = in[0];	// Audio input
	//audio_version float* output = out[0];	// Detected F0

	cpx result;
	//audio_version static float f0;
	float f0;
	float tonal;

	// We are now ready for the main signal loop
	while (n--) {
		if (bufind<bufsize)
			buffer[bufind++]=*input++; //Fill the buffer
		else {
			result = AudioAnalysis::fundamental(buffer, bufsize, type);
			
			if (result.re < 0.5){ //Results make sense only if below the Nyquist freq. //TODO and above the min. freq. trackable with current buffersize
				f0 = result.re * samprate;
				tonal = result.im;
			}
			else{ 
				f0 = 0.; //Means "non valid"
				tonal = 0.;
			}
			
			ToOutFloat(0, f0); //N.B. the output rate refresh is equal to the delay corresponding to the buffer size
			ToOutFloat(1, tonal);

			bufind = 0; //reset buffer index
		}
		//audio_version *output++ = f0;
	}	//end while loop
}  // end m_signal
