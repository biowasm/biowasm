#!/bin/bash

$CXX USalign.cpp -o ../wasi/build/USalign.wasm -O3 -ffast-math $WASI_CFLAGS $WASI_LDFLAGS
$CXX TMalign.cpp -o ../wasi/build/TMalign.wasm -O3 -ffast-math $WASI_CFLAGS $WASI_LDFLAGS
