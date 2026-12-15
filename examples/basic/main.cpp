// test_ICST_DSP.cpp : Test application using the icstdsp lib
//
// This code is part of the ICST DSP Library. It is released under the
// 2-clause BSD license.
// Copyright (c) 2011-2026, Zurich University of the Arts, Stefano Papetti.
// All rights reserved.

#include <cstdio>
#include <iostream>

#include "Common.h"                          // always include this
#include "AudioAnalysis.h"
#include "AudioFile.h"
#include "AudioSynth.h"
#include "BlkDsp.h"
#include "Chart.h"
#include "Neuro.h"
#include "SpecMath.h"

using namespace icstdsp;

int main() {
	const int size = 8;
	float snd[size] = {1.,1.,-1.,-1.,1,1,-1,-1};

    printf("Hello, ICST DSP!\n");

//	BlkDsp::fcos(snd,4);
	BlkDsp::realfft(snd,size);

	for(int i = 0; i < size; i++)
	{
		std::cout << snd[i] << "		";
	}
    return 0;
}

