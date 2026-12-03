#!/bin/bash

make bin/lcs bin/needleman_wunsch bin/smith_waterman CC="$CC $WASI_CFLAGS $WASI_LDFLAGS" TGTFLAGS=-O3

cp bin/lcs ../wasi/build/lcs.wasm
cp bin/needleman_wunsch ../wasi/build/needleman_wunsch.wasm
cp bin/smith_waterman ../wasi/build/smith_waterman.wasm
