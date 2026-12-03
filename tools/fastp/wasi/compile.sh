#!/bin/bash

# DYNAMIC_ZLIB: use the zlib in wasi-sdk, not the copy in the repo
make CXX=$CXX CXXFLAGS="-std=c++11 -O3 -DDYNAMIC_ZLIB $WASI_CFLAGS" LIBS="-lz $WASI_LDFLAGS"
cp fastp ../wasi/build/fastp.wasm
