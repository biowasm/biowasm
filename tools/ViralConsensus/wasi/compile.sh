#!/bin/bash

make CXX=$CXX EXE=../wasi/build/viral_consensus.wasm \
	INCLUDE="-I../../htslib/src" \
	CXXFLAGS="-std=c++11 $WASI_CFLAGS" \
	LIBS="-L../../htslib/src -lhts -lz -lbz2 -llzma $WASI_LDFLAGS"
