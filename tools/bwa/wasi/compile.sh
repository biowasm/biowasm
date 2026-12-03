#!/bin/bash

# -DHAVE_PTHREAD: without it bwa writes a SAM header but no alignments
make CC=$CC AR=$AR CFLAGS="-Wall -Wno-unused-function -O3 $WASI_CFLAGS" DFLAGS="-DHAVE_PTHREAD" LIBS="-lm -lz $WASI_LDFLAGS"
cp bwa ../wasi/build/bwa.wasm
