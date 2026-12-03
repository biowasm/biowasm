#!/bin/bash

$CC wgsim.c -o ../wasi/build/wgsim.wasm -O2 -w $WASI_CFLAGS $WASI_LDFLAGS -lz -lm
