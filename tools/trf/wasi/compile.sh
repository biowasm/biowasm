#!/bin/bash

$CC src/trf.c -o ../wasi/build/trf.wasm -O2 $WASI_CFLAGS $WASI_LDFLAGS -lm
