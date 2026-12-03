#!/bin/bash

# NO_TBB=1: no threading library. POPCNT_CAPABILITY=0: no popcnt assembly instruction. BOWTIE_MM=: no memory-mapped index
make bowtie2-align-s NO_TBB=1 POPCNT_CAPABILITY=0 BOWTIE_MM= CXX=$CXX SSE_FLAG="$WASI_SIMD_CFLAGS" \
	CXXFLAGS="$WASI_CFLAGS $WASI_EXCEPTIONS_CFLAGS" LDFLAGS="$WASI_LDFLAGS $WASI_EXCEPTIONS_LDFLAGS"
cp bowtie2-align-s ../wasi/build/bowtie2-align-s.wasm
