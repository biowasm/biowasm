#!/bin/bash

$CC seqtk.c -o ../wasi/build/seqtk.wasm -O2 $WASI_CFLAGS $WASI_LDFLAGS -lz -lm
