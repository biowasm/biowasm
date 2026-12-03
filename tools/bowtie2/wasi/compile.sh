#!/bin/bash

# ARCH and BITS: no flags from the build machine. POPCNT_CAPABILITY=0: no popcnt assembly instruction. BOWTIE_MM=: no memory-mapped index
# -include type_traits: threadpool.h uses std::result_of without including it
make bowtie2-align-s ARCH=wasm32 BITS=64 POPCNT_CAPABILITY=0 BOWTIE_MM= CXX=$CXX SSE_FLAG="$WASI_SIMD_CFLAGS" \
	CXXFLAGS="-std=c++11 -include type_traits $WASI_CFLAGS $WASI_EXCEPTIONS_CFLAGS" LDFLAGS="$WASI_LDFLAGS $WASI_EXCEPTIONS_LDFLAGS"
cp bowtie2-align-s ../wasi/build/bowtie2-align-s.wasm
