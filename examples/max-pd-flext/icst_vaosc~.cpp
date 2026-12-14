// test_VAOsc~.cpp : test external based on ICST DSP lib and flext

//use the ICST DSP library
#include "Common.h"	// always include this
#include "AudioSynth.h"

using namespace icstdsp;

#include <flext.h>

// check for appropriate flext version
#if !defined(FLEXT_VERSION) || (FLEXT_VERSION < 501)
#error You need at least flext version 0.5.1
#endif

#define external_name "icst_vaosc~\0"



// A flext dsp external ("tilde object") inherits from the class flext_dsp
class icst_vaosc: 
	public flext_dsp	/* N.B. */
{	
	FLEXT_HEADER(icst_vaosc, flext_dsp)

	public:
		icst_vaosc(int shape);	// CONSTRUCTOR
		~icst_vaosc();	// DESTRUCTOR
		
	protected:
		float samprate;
		static const int bufsize = 1; //process sample-by-sample. i.e. no additional buffering other than Pd/Max's internal one
		float invbufsize;

		VAOsc* pVAOsc; //pointer to VAOsc class

	//METHODS PROTOTYPES
		// here we declare the virtual DSP function
		virtual void m_signal(int n, float *const *in, float *const *out);	/* polymorphism */

	//private:
		//static void setup(t_classid c);
		//not used 

	// for every registered method a callback has to be declared
	//not used

}; // end of class declaration for icst_vaosc


FLEXT_NEW_DSP_1("icst_vaosc~ vaosc~", icst_vaosc, int) //two alias names


/**** DEFINITIONS ****/

//// ---- SETUP ----
//void icst_vaosc::setup(t_classid c)
//{
//// --- set up methods (class scope) ---
//// not used: would need FLEXT_HEADER_S
//}


// ---- CONSTRUCTOR ----
icst_vaosc::icst_vaosc(int shape)
{
	//external description
	post("\nLoaded ICST external:");
	post("   %s: Virtual analog oscillator", external_name);
	post("   %s: arg: wave shape (0=saw, 1=pulse)", external_name);

	invbufsize = 1./bufsize;

	samprate = Samplerate();	//Reads host's sample rate but doesn't follow it
								//-> the external needs to be re-created if sample rate changes during the session
	
	pVAOsc = new VAOsc(20000,5,samprate); //Create and initialize a VAOsc
										//Creation arguments: maximum frequency (Hz), minimum frequency (Hz), sample rate
	//post("%s: Minimum frequency: %f Hz", external_name, mfreq);

	pVAOsc->SetShape(shape); //0=saw, 1=pulse
	
	// The constructor of your class is responsible for
	// setting up inlets and outlets and for registering
	// inlet-methods:
	// The descriptions of the inlets and outlets are output				/* N.B. */
	// via the Max/MSP assist method (when mousing over them in edit mode).
	// PD will hopefully provide such a feature as well soon
	AddInSignal("signal: pitch");	// 1 float in (1st inlet) //floats are translated to signals
	AddInSignal("signal: pulse width");	// 1 float in (2nd inlet)
	//AddInSignal("signal: phase modulation");	// 1 float in (3th inlet)

	AddOutSignal("signal: oscillator output");

	//** Below are explicit calls to METHODS for initializing the just created objects **/
	//TODO fare metodo per settare shape

	//post("%s: External initialization completed.", external_name);
	
} // end of CONSTRUCTOR


// ---- DESTRUCTOR ----
icst_vaosc::~icst_vaosc()
{
	if (pVAOsc) delete pVAOsc;
}


//**** METHOD-SPACE ****/
//not used


// ---- DSP FUNCTION ----
// 
// int n: length of signal vector. Loop over this for your signal processing.
// float *const *in, float *const *out: 
//          These are arrays of the signals in the objects signal inlets rsp.
//          oulets. We come to that later inside the function.

void icst_vaosc::m_signal(int n, float* const* in, float* const* out)
{
	const float* ins0 = in[0];	// Pitch
	const float* ins1 = in[1];	// Pulse width (only for pulse wave)
	//const float* ins2 = in[2];	// Phase modulation

	float* outs = out[0];	// Oscillator output

	float audioout[bufsize]; //N.B. if bufsize is > 1 this function must be modified
	float pitch, pwidth;
	int pmod[bufsize] = {}; //N.B. this could be only properly used if bufsize > 1: it represents a table 0..1 for phase modulation

	// We are now ready for the main signal loop
	while (n--) {
		pitch = *ins0++;
		pwidth = *ins1++;
		//pmod = (int) *ins2++; //Since the buffer size is 1, pmod is an array of a single int...

		pVAOsc->Update(audioout, bufsize, invbufsize, pitch, pwidth, pmod);

		*outs++ = *audioout;
	}	//end while loop
}  // end m_signal
