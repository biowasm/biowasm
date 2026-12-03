#!/bin/bash

make CC="$CC $WASI_CFLAGS" CXX="$CXX $WASI_CFLAGS" LIBS="-lm -lz $WASI_LDFLAGS"
cp t-sne ../wasi/build/bhtsne.wasm
