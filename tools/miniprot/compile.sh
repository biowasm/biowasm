#!/bin/bash

WASM_FLAGS="$EM_FLAGS --preload-file test/@/miniprot/"
DIR_SIMDE="$(cd ../simde && pwd)"

# nasw-sse.c includes <smmintrin.h> under __SSE4_1__; route it to SIMDe when there is no wasm SIMD
mkdir -p shim
echo "#include <simde/x86/sse4.1.h>" > shim/smmintrin.h

# Non-SIMD
echo "Compiling without SIMD"
make clean
emmake make CC=emcc AR=emar \
	CFLAGS="-O3 -std=c99 -s USE_ZLIB=1 -D__SSE4_1__ -DSIMDE_ENABLE_NATIVE_ALIASES -I$(pwd)/shim -I${DIR_SIMDE}" \
	libminiprot.a main.o
emcc main.o libminiprot.a -o ../build/miniprot.js -O3 $WASM_FLAGS $EM_FLAGS_SIMD

# SIMD
echo "Compiling with SIMD"
make clean
emmake make CC=emcc AR=emar \
	CFLAGS="-O3 -std=c99 -s USE_ZLIB=1 -msimd128 -msse4.1" \
	libminiprot.a main.o
emcc main.o libminiprot.a -o ../build/miniprot-simd.js -O3 -msimd128 $WASM_FLAGS
