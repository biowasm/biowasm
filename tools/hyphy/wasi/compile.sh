#!/bin/bash

cmake $WASI_CMAKE_FLAGS -DNOAVX=ON \
	-DCMAKE_C_FLAGS="$WASI_CFLAGS" \
	-DCMAKE_CXX_FLAGS="-include alloca.h -include stdlib.h -include string.h -include unistd.h -include wasi-extras.h $WASI_CFLAGS $WASI_EXCEPTIONS_CFLAGS" \
	-DCMAKE_EXE_LINKER_FLAGS="$WASI_LDFLAGS $WASI_EXCEPTIONS_LDFLAGS" .
make hyphy
cp hyphy ../wasi/build/hyphy.wasm
