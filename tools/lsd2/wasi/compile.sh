#!/bin/bash

$CXX -std=c++11 -O2 $WASI_CFLAGS src/*.cpp -o ../wasi/build/lsd2.wasm $WASI_LDFLAGS
