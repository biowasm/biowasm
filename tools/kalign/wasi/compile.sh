#!/bin/bash

cmake -B build-wasi $WASI_CMAKE_FLAGS -DBUILD_SHARED_LIBS=OFF -DBUILD_TESTING=OFF -DCMAKE_C_FLAGS="$WASI_CFLAGS" -DCMAKE_EXE_LINKER_FLAGS="$WASI_LDFLAGS" .
make -C build-wasi -j4 kalign-bin

cp build-wasi/src/kalign ../wasi/build/kalign.wasm
