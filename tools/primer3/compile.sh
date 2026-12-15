#!/bin/bash

cd src
emmake make CC=emcc CXX=em++ AR=emar RANLIB=emranlib LDFLAGS= LDLIBS="$EM_FLAGS" \
	PRIMER_EXE=../../build/primer3_core.js NTTHAL_EXE=../../build/ntthal.js OLIGOTM_EXE=../../build/oligotm.js \
	../../build/primer3_core.js ../../build/ntthal.js ../../build/oligotm.js
