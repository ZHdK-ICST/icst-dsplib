/**
 * @file Neuro.h
 * @brief Neural networks, Kohonen self-organizing maps, k-means, PCA, and FastICA.
 *
 * This code is part of the ICST DSP Library. It is released under the
 * 2-clause BSD license.
 * Copyright (c) 2008-2010, Zurich University of the Arts, Beat Frei.
 * Copyright (c) 2011-2026, Zurich University of the Arts, Stefano Papetti.
 * All rights reserved.
 */

#ifndef _ICST_DSPLIB_NEURO_INCLUDED
#define _ICST_DSPLIB_NEURO_INCLUDED

namespace icstdsp {		// begin library specific namespace

/** @name Neuron activation types
 *  @{
 */
const int NT_SIG = 0;				///< Sigmoidal nonlinearity: @c tanh(input sum).
const int NT_LIN = 1;				///< Linear: @c input sum.
const int NT_BIN = 2;				///< Binary step: @c 1.0f if input sum >= 0, @c -1.0f otherwise.
/** @} */

/** @name Axons::Reset() weight initialization modes
 *  @{
 */
const int WI_ZERO = 0;				///< Zero all weights.
const int WI_ZEROBIASRNDOTHER = 1;	///< Zero bias weights, randomize all other weights.
const int WI_RND = 2;				///< Randomize all weights.
/** @} */

/**
 * @brief A layer of @c k neurons with a constant bias node at index @c 0.
 *
 * Structure:
 * - @c k neurons `{N1, N2, ..., Nk}` accessible via @c n[1..k].
 * - A constant bias node at @c n[0] (initialized to @c 1.0f).
 *
 * Connect layers using Axons; exchange data with external code by reading/writing @c n[1..k] directly.
 *
 * @note Neurons is non-copyable.
 */
class Neurons
{
public:
	/**
	 * @brief Creates a layer of @p k neurons and initializes bias node @c n[0] to @c 1.
	 * @param[in] k    Number of neurons (excluding bias node).
	 * @param[in] type Activation type (@c NT_SIG, @c NT_LIN, or @c NT_BIN; default: @c NT_SIG).
	 * @note Choose @c k = 4*m - 1 (for any integer @c m) for fastest SSE processing.
	 */
	Neurons(int k,
			int type=NT_SIG);
	/** @brief Destroys the neuron layer and frees internal storage. */
	~Neurons();
	/**
	 * @brief Returns the number of neurons in this layer.
	 * @return Number of neurons @c k, or @c -1 on allocation failure.
	 */
	int GetNofNeurons();
	/**
	 * @brief Returns the neuron activation type (@c NT_SIG, @c NT_LIN, or @c NT_BIN).
	 * @return Activation type constant.
	 */
	int GetType();
	/**
	 * @brief Neuron values array: @c n[1..k] hold `{N1, ..., Nk}` and @c n[0] is the constant bias node.
	 * @note Do not overwrite @c n[0] directly.
	 */
	float* n;
private:						
	int nn;						// number of internal nodes
	int ntype;					// neuron type
	Neurons& operator = (const Neurons& src);
	Neurons(const Neurons& src);
};

/**
 * @brief Connects two Neurons layers and provides feedforward, backpropagation, Hebbian, and GHA learning.
 *
 * Supports both continuous (default) and batch weight updates:
 * - **Connection:** Create Neurons layers and connect them with Axons. You may also connect
 *   a Neurons object to itself (recurrent), in which case FeedForward() updates neurons serially
 *   in ascending index order.
 * - **Evaluation:** Write input to @c n[1..k] of the topmost Neurons layer, call FeedForward()
 *   top-down for every Axons object, and read the output from @c n[1..k] of the bottom Neurons layer.
 * - **Backpropagation learning:**
 *   1. Evaluate the input training vector (reading the output is optional).
 *   2. Call `BackPropagate(lrate, target)` on the bottom Axons.
 *   3. Call `BackPropagate(lrate)` bottom-up on intermediate Axons (excluding the topmost).
 *   4. Call `BackPropagate(lrate, NULL, true)` on the topmost Axons.
 *   (If bottom == topmost Axons, call `BackPropagate(lrate, target, true)`.)
 * - **Generalized Hebbian Algorithm (GHA):**
 *   1. Initialize weights via `Reset(WI_ZEROBIASRNDOTHER)`.
 *   2. Loop: write input vector to @c n[1..k] of input Neurons, call FeedForward(), then call `GHA(lrate)`.
 *   If output neurons are linear (@c NT_LIN), the output neuron weights converge to the ordered
 *   principal components of the input set (higher index = lower significance), the input is approximated
 *   by `sum(i=1..k) n[i] * weights(i)`, and a zero-mean input set yields MSE-optimal components.
 *
 * @note Axons is non-copyable.
 */
class Axons
{
public:
	/**
	 * @brief Creates a weight matrix connecting @p in to @p out with randomized weights.
	 * @param[in] in  Pointer to input Neurons layer.
	 * @param[in] out Pointer to output Neurons layer.
	 */
	Axons(	Neurons* in,
			Neurons* out	);
	/** @brief Destroys the Axons object and frees weight matrices. */
	~Axons();
	/**
	 * @brief Initializes or resets connection weights.
	 * @param[in] mode Weight initialization mode (@c WI_ZERO, @c WI_ZEROBIASRNDOTHER, or @c WI_RND).
	 */
	void Reset(int mode=WI_RND);
	/** @brief Propagates activations from input neurons to output neurons. */
	void FeedForward();
	/** @brief Enables batch learning (weight deltas accumulate without modifying active weights). */
	void EnableBatchLearning();
	/** @brief Disables batch learning and applies accumulated weight deltas. */
	void DisableBatchLearning();
	/**
	 * @brief Performs one backpropagation step.
	 * @param[in] lrate Learning rate.
	 * @param[in] out   If non-null, treat output neurons as the output layer with target vector
	 *                  `out[0..output_neurons-1] = {O1, O2, ..., Ok}`.
	 * @param[in] in    If @c true, treat input neurons as the network input layer.
	 */
	void BackPropagate(
			float lrate=0,
			float* out=NULL,
			bool in=false	);
	/**
	 * @brief Performs a simple Hebbian weight update based on current input/output neuron values.
	 * @param[in] lrate Learning rate.
	 * @note Bias weights are ignored.
	 */
	void Hebb(float lrate);
	/**
	 * @brief Updates weights using the Generalized Hebbian Algorithm (GHA).
	 * @param[in] lrate Learning rate.
	 */
	void GHA(float lrate);
	/**
	 * @brief Reads weights originating from input neuron @p n.
	 * @param[out] d Weight array `d[0..output_neurons]` where `d[i]` is the weight to output neuron @c i.
	 * @param[in]  n Input neuron index (@c 0 for the bias node).
	 * @note `d[0]` is set to @c 0 because bias nodes have no input port.
	 */
	void ReadInputWeights(
			float* d, int n);
	/**
	 * @brief Writes weights originating from input neuron @p n.
	 * @param[in] d Weight array `d[0..output_neurons]` where `d[i]` is the weight to output neuron @c i.
	 * @param[in] n Input neuron index (@c 0 for the bias node).
	 * @note `d[0]` is ignored because bias nodes have no input port.
	 */
	void WriteInputWeights(
			float* d, int n);
	/**
	 * @brief Reads weights feeding into output neuron @p n.
	 * @param[out] d Weight array `d[0..input_neurons]` where `d[0]` is the bias weight and `d[i]` is the weight from input neuron @c i.
	 * @param[in]  n Output neuron index (@c > 0).
	 */
	void ReadOutputWeights(
			float* d, int n);
	/**
	 * @brief Writes weights feeding into output neuron @p n.
	 * @param[in] d Weight array `d[0..input_neurons]` where `d[0]` is the bias weight and `d[i]` is the weight from input neuron @c i.
	 * @param[in] n Output neuron index (@c > 0).
	 */
	void WriteOutputWeights(
			float* d, int n);
private:
	float* w;					// weights w[i + j*(input_neurons+1)],
								// i=0..input_neurons, j=0..output_neurons-1
	float* dw;					// batch learning delta weights, structure as w
	float* weff;				// points to currently updated weights (w or dw)
	Neurons* pin;				// pointer to input neurons
	Neurons* pon;				// pointer to output neurons
	float* xsav;				// working array used in BackPropagate 
	bool blon;					// true: batch learning on
	bool recurrent;				// true: input = output neurons
	Axons& operator = (const Axons& src);
	Axons(const Axons& src);
};

/**
 * @brief Kohonen self-organizing feature map, vector quantizer, and k-means clustering engine.
 *
 * Output nodes are initialized from node @c 0 upward with the first processed input vectors.
 * Decay rates follow `value <- value * exp(-decay)` per Learn() call.
 *
 * @note Kohonen is non-copyable.
 */
class Kohonen
{
public:
	/**
	 * @brief Creates a Kohonen / vector quantization / k-means map.
	 * @param[in] nodes Number of output nodes.
	 * @param[in] vsize Input vector dimension.
	 * @param[in] lrate Initial learning rate.
	 * @param[in] alpha Learning rate decay per Learn() call.
	 * @param[in] beta  Neighborhood decay (for distance = @c 1.0f).
	 * @param[in] dist  Optional node topology matrix `dist[nodes * nodes]` specifying inter-node distances.
	 * @note If @p vsize > 63, making @p vsize a multiple of 4 yields fastest SSE processing.
	 */
	Kohonen(int nodes,
			int vsize,
			float lrate,
			float alpha=0,
			float beta=0,
			float* dist=NULL);
	/** @brief Destroys the Kohonen map and frees internal buffers. */
	~Kohonen();
	/** @brief Resets the network to its post-construction state. */
	void Reset();
	/**
	 * @brief Finds the output node closest to input vector @p d.
	 * @param[in] d Input vector `d[0..vsize-1]` to classify.
	 * @return Index of the winning output node.
	 * @note Faster with @p d 16-byte aligned and @p vsize a multiple of 4 larger than 63.
	 */
	int GetNode(float* d);
	/**
	 * @brief Copies the prototype vector of output node @p node into @p d.
	 * @param[out] d    Destination buffer `d[0..vsize-1]`.
	 * @param[in]  node Output node index.
	 */
	void GetVector(	float* d,
					int node );
	/**
	 * @brief Updates the map using a single training vector @p d.
	 * @param[in] d Input vector `d[0..vsize-1]` to learn.
	 * @note Faster with @p d 16-byte aligned and @p vsize a multiple of 4 larger than 63.
	 */
	void Learn(	float* d );
	/**
	 * @brief Performs k-means clustering on a batch of input vectors.
	 * @param[in]  d      Contiguous array of input vectors `d[vecs * vsize]` laid out as `{vec0, ..., vec_{vecs-1}}`.
	 * @param[in]  vecs   Number of input vectors.
	 * @param[out] kmnode Assigned cluster node index per input vector `kmnode[0..vecs-1]`.
	 * @return Number of iterations performed.
	 * @note Faster with @p d 16-byte aligned and @p vsize a multiple of 4 larger than 63.
	 */
	int KMeans(	float* d,
				int vecs,
				int* kmnode	);
private:
	float* w;					// weights w[i+j*vsize], i=0..vsize-1,j=0..nodes-1
	float* nbh;					// neighborhood nbh[i+j*nodes], i,j=0..nodes-1
	float* dnbh;				// nbh decay dnbh[i+j*nodes], i,j=0..nodes-1
	int* cnt;					// vectors per node (KMeans only)
	float ilr;					// initital learning rate
	float lr;					// current learning rate
	float dlr;					// learning rate decay
	int nn;						// number of output nodes
	int vsz;					// input vector size
	int initcnt;				// init node counter
	Kohonen& operator = (const Kohonen& src);
	Kohonen(const Kohonen& src);
};

/**
 * @brief Principal Component Analysis (PCA) and Independent Component Analysis (FastICA).
 *
 * Computed components are orthonormal, zero-mean, and have arbitrary sign.
 */
class PCA
{
public:
	/**
	 * @brief Computes up to @p n principal components of a set of @p vecs vectors.
	 * @param[out]    pcs   Principal components `pcs[n * vsize]` laid out as `{comp0, ..., comp_{n-1}}`,
	 *                      ordered from most significant (index 0) to least significant.
	 * @param[out]    mean  Arithmetic mean vector `mean[0..vsize-1]` of the input vectors.
	 * @param[out]    var   Relative variance explained by each component `var[0..n-1]` (fraction of total variance).
	 * @param[in,out] d     Input vectors `d[vecs * vsize]` `{vec0, ..., vec_{vecs-1}}`;
	 *                      overwritten with residuals (original data minus reconstruction from components).
	 * @param[in]     vsize Vector dimension.
	 * @param[in]     vecs  Number of input vectors.
	 * @param[in]     n     Number of principal components to compute.
	 * @return Number of components actually computed.
	 * @note Faster with both @p d and @p pcs 16-byte aligned and @p vsize a multiple of 4.
	 */
	static int pcomp(
			float* pcs,
			float* mean,
			float* var,
			float* d,
			int vsize,
			int vecs,
			int n		);

	/**
	 * @brief Decomposes a vector @p d into weighted principal components plus optional mean and residual.
	 *
	 * Satisfies `original_d = sum(i = 0..n-1) a[i] * comp(i) + mean + residual`.
	 *
	 * @param[out]    a     Component weights `a[0..n-1]`.
	 * @param[in]     pcs   Principal components `pcs[n * vsize]`.
	 * @param[in,out] d     Input vector `d[0..vsize-1]`; overwritten with the residual.
	 * @param[in]     vsize Vector dimension.
	 * @param[in]     n     Number of components.
	 * @param[in]     mean  Optional mean vector `mean[0..vsize-1]` (subtracted before projection if non-null).
	 * @note Faster with both @p pcs and @p d 16-byte aligned and @p vsize a multiple of 4.
	 */
	static void decompose(
			float* a,
			float* pcs,
			float* d,
			int vsize,
			int n,
			float* mean=NULL );

	/**
	 * @brief Composes a vector from a residual, weighted principal components, and optional mean.
	 *
	 * Computes `d <- d + sum(i = 0..n-1) a[i] * comp(i) + mean`.
	 *
	 * @param[in,out] d     Input residual `d[0..vsize-1]`; overwritten with the reconstructed vector.
	 * @param[in]     pcs   Principal components `pcs[n * vsize]`.
	 * @param[in]     a     Component weights `a[0..n-1]`.
	 * @param[in]     vsize Vector dimension.
	 * @param[in]     n     Number of components.
	 * @param[in]     mean  Optional mean vector `mean[0..vsize-1]` (added if non-null).
	 * @note Faster with both @p d and @p pcs 16-byte aligned and @p vsize a multiple of 4.
	 */
	static void compose(
			float* d,
			float* pcs,
			float* a,
			int vsize,
			int n,
			float* mean=NULL );

	/**
	 * @brief Converts @p n principal components into @p m independent components via FastICA.
	 * @param[out] ics   Independent components `ics[m * vsize]` `{comp0, ..., comp_{m-1}}`.
	 * @param[in]  pcs   Principal components `pcs[n * vsize]` `{comp0, ..., comp_{n-1}}`.
	 * @param[in]  vsize Vector dimension.
	 * @param[in]  m     Number of independent components to compute (@c m <= n).
	 * @param[in]  n     Number of input principal components.
	 * @note Faster with @p pcs 16-byte aligned and @p vsize a multiple of 4.
	 */
	static void ica(
			float* ics,
			float* pcs,
			int vsize,
			int m,
			int n		);
};

}	// end library specific namespace

#endif

