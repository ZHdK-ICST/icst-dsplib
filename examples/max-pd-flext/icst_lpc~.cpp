// test_LPC_analysis~.cpp : test external based on ICST DSP lib and flext
//
// How LPC analysis works: 
// 1. Calculate autocorrelation on input signal (assuming that the signal can be predicted as a linear combination of previous samples);
// 2. Apply Levinson-Durbin recursion to find coeff. of A(z) (later used also in 1/A(z));
// 3. Calculate residual from input signal by filtering with the "whitening filter" A(z);
// 4. Extract the energy and pitch of the residual (also tell if it's a voiced/unvoiced signal)
//
// How LPC synthesis works:
// 1. Restore the original signal from residual by filtering with "all-pole formant filter" 1/A(Z) (which can be in direct or lattice form).
//
// ***   Code example   ***
// const int order = 10;
// double a[order + 1], k[order];
// float rm[order + 1], c[order];
//
// BlkDsp::set(c, 0, order); //set all elements of c[] to 0
// BlkDsp::bacorr(rm, insignal, order+1, 1000); //calculate biased autocorrelation on "insignal" over 1000 samples,
//												-> output: rm[].
// result = lpdurbin(a, k, rm, order); //solve rm[] * a[1 ..] = [err 0..0] for a[] and err, 
//TODO non credo sia esatto parlare di errore qui! L'errore si ottiene filtrando l'input con A(z), oppure a^T R a.
//										-> output: a[order+1] (linear prediction coeff.), k[order] (reflection coefficients),
//										a[order+1] can be used in lpanalyze() and lpdsynth(),
//										k[order] can be used in lplsynth().
// if (result.re == 1.0f) {handle unstable solution, never occurs with biased autocorrelation}
//
// lpanalyze(inoutsignal, c, a, 1000, order); //calculate the residual on "inoutsignal" over 1000 samples,
//											-> output: "inoutsignal".
// ***   End code example  ***

//use the ICST DSP library
#include "Common.h"	// always include this
#include "AudioAnalysis.h"
#include "BlkDsp.h"

using namespace icstdsp;

#include <flext.h>

// check for appropriate flext version
#if !defined(FLEXT_VERSION) || (FLEXT_VERSION < 501)
#error You need at least flext version 0.5.1
#endif

#define external_name "icst_lpc~\0"


// A flext dsp external ("tilde object") inherits from the class flext_dsp
class icst_lpc: 
	public flext_dsp	/* N.B. */
{	
	FLEXT_HEADER(icst_lpc, flext_dsp)

	public:
		icst_lpc(int ord, int fRate);	// CONSTRUCTOR
		~icst_lpc();	// DESTRUCTOR
		
	protected:
		int order; //lpc order

		int bufsize;
		float* inBuffer; //to accumulate the input signal
		float* outBuffer; //to accumulate the output signal
		float* resynth;

		double* a; //coefficients for direct-form implementation of A(z) (autocorrelation coeff.)
		double* k; //coefficients for lattice implementation of A(z)
		float* rm; //residual
		float* c; //continuation data
		double* c2; //continuation data

	//METHODS PROTOTYPES
		// here we declare the virtual DSP function
		virtual void m_signal(int n, float *const *in, float *const *out);	/* polymorphism */

	//private:
		//static void setup(t_classid c);
		//not used 

	// for every registered method a callback has to be declared
	//not used

}; // end of class declaration for icst_lpc


FLEXT_NEW_DSP_2("icst_lpc~", icst_lpc, int, int)


/**** DEFINITIONS ****/

//// ---- SETUP ----
//void icst_lpc::setup(t_classid c)
//{
//// --- set up methods (class scope) ---
//// not used: would need FLEXT_HEADER_S
//}


// ---- CONSTRUCTOR ----
icst_lpc::icst_lpc(int ord, int fRate)
{
	//external description
	post("\nLoaded ICST external:");
	post("   %s: LPC analysis", external_name);

	bufsize = (int)fRate*Samplerate()/1000.; //calculate the buffer size (samples) given a certain frame rate (ms)
	inBuffer = new float[bufsize];
	outBuffer = new float[bufsize];
	if (!(inBuffer || outBuffer)) 
		error("%s: Out of memory!", external_name); //check

	order = ord;
	a = new double[order+1];
	k = new double[order];
	rm = new float[order+1];
	c = new float[order];
	if (!(a || k || rm || c)) 
		error("%s: Out of memory!", external_name);

	resynth = new float[bufsize];
	c2 = new double[order];
	for (int i=0; i<order; i++)
		c2[i] = 0;


	BlkDsp::set(inBuffer, 0, bufsize); //Initialize to 0
	BlkDsp::set(outBuffer, 0, bufsize); //Initialize to 0
	BlkDsp::set(c, 0, order); //Initialize to 0
	
	// The constructor of your class is responsible for
	// setting up inlets and outlets and for registering
	// inlet-methods:
	// The descriptions of the inlets and outlets are output				/* N.B. */
	// via the Max/MSP assist method (when mousing over them in edit mode).
	// PD will hopefully provide such a feature as well soon
	AddInSignal("signal: audio input");	// 1 float in (1st inlet) //floats are translated to signals

	AddOutSignal("signal: residual");
	AddOutSignal("signal: resynthesis");

	AddOutFloat("float: f0");
	AddOutFloat("float: measure of tonality (0=noise .. 1=pure tone)");
	AddOutFloat("float: energy");
	AddOutList("list: a[order+1]");
	AddOutList("list: k[order]");

	//** Below are explicit calls to METHODS for initializing the just created objects **/
	//not used
	
	//post("%s: External initialization completed.", external_name);
	
} // end of CONSTRUCTOR


// ---- DESTRUCTOR ----
icst_lpc::~icst_lpc()
{
	if (inBuffer) delete []inBuffer;
	if (outBuffer) delete []outBuffer;
	if (a) delete []a;
	if (k) delete []k;
	if (rm) delete []rm;
	if (c) delete []c;
}


//**** METHOD-SPACE ****/
//not used


// ---- DSP FUNCTION ----
// 
// int n: length of signal vector. Loop over this for your signal processing.
// float *const *in, float *const *out: 
//          These are arrays of the signals in the objects signal inlets rsp.
//          oulets. We come to that later inside the function.

void icst_lpc::m_signal(int n, float* const* in, float* const* out)
{
	const float* input = in[0];	// Input audio signal
	float* output = out[0];	// Residual signal
	float* resy = out[1];

	static int i; //incrementing buffer index: must retain its value between different calls
	//static int j = bufsize; //decrementing buffer index

	AtomList af(order+1); //copies of a[] and k[] for output purpose
	AtomList kf(order);

	// We are now ready for the main signal loop
	while (n--) {
		if (i<(bufsize-1)) {
			inBuffer[i] = *input++; //fill inBuffer
			*resy++ = resynth[i];
			*output++ = outBuffer[i++]; //empty outBuffer
			//N.B. i is only incremented at the end
		}
		else { 
			inBuffer[i] = *input++; //fill inBuffer (last sample)
			*resy++ = resynth[i];
			*output++ = outBuffer[i++]; //empty outBuffer (last sample)
			//post("i = %d", i);
			
			BlkDsp::bacorr(rm, inBuffer, order+1, bufsize); //calculate biased autocorrelation on "inBuffer" -> output: rm[].
			
			//result = 
			AudioAnalysis::lpdurbin(a, k, rm, order); //solve rm[] * a[1 ..] = [err 0..0] for a[] and err, 
									//-> output: a[order+1] (linear prediction coeff.), k[order] (reflection coefficients),
									//a[order+1] can be used in lpanalyze() and lpdsynth(),
									//k[order] can be used in lplsynth().
			//if (result.re == 1.0f) {handle unstable solution, never occurs with biased autocorrelation}

			BlkDsp::copy(outBuffer, inBuffer, bufsize);
			AudioAnalysis::lpanalyze(outBuffer, c, a, bufsize, order); //Filter "outBuffer" (initially = "inBuffer") with A(z) 
																	   //obtaining its residual -> output "outBuffer".
			//N.B. lpanalyze() attualmente converte i coeff double in float e li usa nel fir. Il fir potrebbe anche funzionare con double.
			//TODO tra l'altro in questo modo evito un new e un delete

			BlkDsp::copy(resynth, outBuffer, bufsize);
			AudioAnalysis::lplsynth(resynth, c2, k, bufsize, order);

			//Descrizione outputs:
			//1) residuo (devi risinc il segnale -> problema sinc tra segnale e coefficienti in output -> fare come segnale anche coeff), 
			// TODO 2) pitch del residuo, 3) tonality del residuo, 4) energy (?? result.im di lpdurbin)
			//5) coeff a, 6) coeff k

			for(int l = 0; l<(order+1); ++l)
				SetFloat(af[l],(float)a[l]);
			for(int l = 0; l<(order); ++l) //TODO ottimizzare mettendo in 1 solo for
				SetFloat(kf[l],(float)k[l]);

			ToOutList(4, af);
			ToOutList(5, kf);

			//N.B. the output rate refresh is equal to the delay corresponding to the buffer size

			i=0; //reset buffer index
		}
	}	//end while loop
}  // end m_signal
