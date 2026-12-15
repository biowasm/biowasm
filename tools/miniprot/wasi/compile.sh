#!/bin/bash
set -e

# Same patch as the browser build
git apply ../patches/$BRANCH.patch

make -j4 CC=$CC AR=$AR CFLAGS="-O3 -std=c99 $WASI_SIMD_CFLAGS $WASI_CFLAGS" LIBS="-lz -lm $WASI_LDFLAGS"
cp miniprot ../wasi/build/miniprot.wasm
