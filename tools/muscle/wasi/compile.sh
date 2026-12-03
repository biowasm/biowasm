#!/bin/bash

cd src/
make CXX=$CXX CPPFLAGS="-DNDEBUG $WASI_CFLAGS" CXXFLAGS="-O3 -ffast-math" LDFLAGS="$WASI_LDFLAGS"
cp Linux/muscle ../../wasi/build/muscle.wasm
