#!/bin/bash

cd source
make CC=$CXX FLAGS="-O2 $WASI_CFLAGS" LIBM="$WASI_LDFLAGS" NAME=../../wasi/build/trimal.wasm NAME2=../../wasi/build/readal.wasm NAME3=../../wasi/build/statal.wasm
