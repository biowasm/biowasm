#!/bin/bash

make sse2only=1 CC=$CC AR=$AR CFLAGS="-O2 $WASI_SIMD_CFLAGS $WASI_CFLAGS" LIBS="-lm -lz $WASI_LDFLAGS" minimap2
cp minimap2 ../wasi/build/minimap2.wasm
