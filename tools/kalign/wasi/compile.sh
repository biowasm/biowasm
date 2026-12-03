#!/bin/bash

sudo apt-get install -y libtool
./autogen.sh
./configure $WASI_CONFIGURE_FLAGS --without-openmp CFLAGS="-O3 $WASI_SIMD_CFLAGS $WASI_CFLAGS" LDFLAGS="$WASI_LDFLAGS" \
	ac_cv_func_malloc_0_nonnull=yes ac_cv_func_realloc_0_nonnull=yes
make

cp src/kalign ../wasi/build/kalign.wasm
