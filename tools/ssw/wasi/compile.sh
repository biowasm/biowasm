#!/bin/bash

cd src/
make ssw_test CC=$CC CFLAGS="-O3 $WASI_SIMD_CFLAGS $WASI_CFLAGS $WASI_LDFLAGS"

cp ssw_test ../../wasi/build/ssw.wasm
