#!/bin/bash

cd src
make CC=$CC CXX=$CXX AR=$AR RANLIB=$RANLIB CC_OPTS="$WASI_CFLAGS -mllvm -wasm-enable-sjlj -mllvm -wasm-use-legacy-eh=false" LDFLAGS= LDLIBS="-lsetjmp $WASI_LDFLAGS" \
	PRIMER_EXE=../../wasi/build/primer3_core.wasm NTTHAL_EXE=../../wasi/build/ntthal.wasm OLIGOTM_EXE=../../wasi/build/oligotm.wasm \
	../../wasi/build/primer3_core.wasm ../../wasi/build/ntthal.wasm ../../wasi/build/oligotm.wasm
