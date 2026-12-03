#!/bin/bash

make CC=$CC AR=$AR CFLAGS="-std=c99 -O2 $WASI_CFLAGS" LIBS="-lz -lm $WASI_LDFLAGS"
cp gfatools ../wasi/build/gfatools.wasm
