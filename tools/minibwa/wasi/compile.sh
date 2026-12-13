#!/bin/bash
set -e

# Same patch as the browser build
git apply ../patches/$BRANCH.patch

make -j4 CC=$CC AR=$AR wasm=1 CFLAGS="-O3 -std=c99 $WASI_SIMD_CFLAGS $WASI_CFLAGS" WASM_FLAGS="-lz $WASI_LDFLAGS"
cp minibwa ../wasi/build/minibwa.wasm
