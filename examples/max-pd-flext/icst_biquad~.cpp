// test_biquad~.cpp : test external based on ICST DSP lib and flext
// filter transfer function: H(z) = (b0 + b1*z^-1 + b2*z^-2) / (1 + a1*z^-1 + a2*z^-2)

//use the ICST DSP library
#include "Common.h"	// always include this
#include "BlkDsp.h"

using namespace icstdsp;

#include <flext.h>

// check for appropriate flext version
#if !defined(FLEXT_VERSION) || (FLEXT_VERSION < 501)
#error You need at least flext version 0.5.1
#endif

#define external_name "icst_biquad~\0"


// A flext dsp external ("tilde object") inherits from the class flext_dsp
class icst_biquad: 
	public flext_dsp	/* N.B. */
{	
	FLEXT_HEADER(icst_biquad, flext_dsp)

	public:
		icst_biquad(int argc, t_atom *argv);	// CONSTRUCTOR with 5 args
		~icst_biquad();	// DESTRUCTOR
		
	protected:
		static const int bufsize = 1; //process sample-by-sample. i.e. no additional buffering other than Pd/Max's internal one

		//double b[3]; //filter coefficients
		//double a[3]; //a[0] is never actually used (internally set to 1)
		
	//METHODS PROTOTYPES
		// here we declare the virtual DSP function
		virtual void m_signal(int n, float *const *in, float *const *out);	/* polymorphism */

	//private:
		//static void setup(t_classid c);
		//not used 

	// for every registered method a callback has to be declared
	//not used

}; // end of class declaration for icst_biquad


FLEXT_NEW_DSP_V("icst_biquad~", icst_biquad) //4 or more args require FLEXT_NEW_DSP_V (variable number of args)


/**** DEFINITIONS ****/

//// ---- SETUP ----
//void icst_biquad::setup(t_classid c)
//{
//// --- set up methods (class scope) ---
//// not used: would need FLEXT_HEADER_S
//}


// ---- CONSTRUCTOR ----
icst_biquad::icst_biquad(int argc, t_atom *argv)
{
	//external description
	post("\nLoaded ICST external:");
	post("   %s: Biquad filter", external_name);

	//TODO
	//Initialize filter coefficients
	//a[0]=1.;
	//if (argc == 5){		//correct number of args
	//	b[0]=GetAFloat(argv[0]);	//GetAFloat is needed to convert t_atom to float
	//	b[1]=GetAFloat(argv[1]);
	//	b[2]=GetAFloat(argv[2]);
	//	a[1]=GetAFloat(argv[3]);
	//	a[2]=GetAFloat(argv[4]);}
	//else{				//wrong number of args -> bypass input signal (no filtering)
	//	post("%s: Arguments must be 5: b0, b1, b2, a1, a2", external_name);
	//	post("%s: Initialized to b0=1, b1=0, b2=0, a1=0, a2=0", external_name);
	//	b[0]=1.; 
	//	b[1]=0.;
	//	b[2]=0.;
	//	a[1]=0.;
	//	a[2]=0.;}

	// The constructor of your class is responsible for
	// setting up inlets and outlets and for registering
	// inlet-methods:
	// The descriptions of the inlets and outlets are output				/* N.B. */
	// via the Max/MSP assist method (when mousing over them in edit mode).
	// PD will hopefully provide such a feature as well soon
	AddInSignal("signal: audio input");	// 1 float in (1st inlet) //floats are translated to signals
	AddInSignal("signal: b0 coeff.");	// 1 float in (2nd inlet)
	AddInSignal("signal: b1 coeff.");	// 1 float in (3th inlet)
	AddInSignal("signal: b2 coeff.");	// 1 float in (4th inlet)
	AddInSignal("signal: a1 coeff.");	// 1 float in (5th inlet)
	AddInSignal("signal: a2 coeff.");	// 1 float in (6th inlet)

	AddOutSignal("signal: filtered audio");

	//** Below are explicit calls to METHODS for initializing the just created objects **/
	//not used
	
	//post("%s: External initialization completed.", external_name);
	
} // end of CONSTRUCTOR


// ---- DESTRUCTOR ----
icst_biquad::~icst_biquad()
{
}


//**** METHOD-SPACE ****/
//not used


// ---- DSP FUNCTION ----
// 
// int n: length of signal vector. Loop over this for your signal processing.
// float *const *in, float *const *out: 
//          These are arrays of the signals in the objects signal inlets rsp.
//          oulets. We come to that later inside the function.

void icst_biquad::m_signal(int n, float* const* in, float* const* out)
{
	const float* ins0 = in[0];	// Input audio signal
	const float* ins1 = in[1];	// b0 coeff.
	const float* ins2 = in[2];	// b1 coeff.
	const float* ins3 = in[3];	// b2 coeff.
	const float* ins4 = in[4];	// a1 coeff.
	const float* ins5 = in[5];	// a2 coeff.

	float* outs = out[0];	//  Filtered signal

	float* input;

	double b[3]; //filter coefficients
	double a[3]; //a[0] is never actually used (internally set to 1)

	double c[2]; //continuation data
	c[0]=c[1]=0; //Intialize continuation data

	// We are now ready for the main signal loop
	while (n--) {	
		input = (float*)ins0++; //copying to cast to compatible type (removing const)
		
		//if (*ins1 != b[0])
			b[0]=*ins1++;
		//if (*ins2 != b[1])
			b[1]=*ins2++; 
		//if (*ins3 != b[2])
			b[2]=*ins3++;
		//if (*ins4 != a[1])
			a[1]=*ins4++; 
		//if (*ins5 != a[2])
			a[2]=*ins5++;
		
		BlkDsp::biquad(input, bufsize, a, b, c);
			
		*outs++ = *input;
	}	//end while loop
}  // end m_signal
