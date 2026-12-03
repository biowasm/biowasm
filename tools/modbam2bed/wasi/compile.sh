#!/bin/bash

# argp, which wasi-sdk's libc doesn't have
curl -sSfL https://www.lysator.liu.se/~nisse/misc/argp-standalone-1.3.tar.gz | tar -xz
cd argp-standalone-1.3
./configure $WASI_CONFIGURE_FLAGS CFLAGS="-O2 -fgnu89-inline $WASI_CFLAGS"
make libargp.a AR=$AR RANLIB=$RANLIB
cd ..

# NOTHREADS: no thread pool. WASM: skip the resource limit checks
$CC -O2 -DNOTHREADS -DWASM $WASI_CFLAGS -Isrc -Iargp-standalone-1.3 -I../../htslib/src \
	src/modbam2bed.c src/common.c src/counts.c src/bamiter.c src/args.c \
	argp-standalone-1.3/libargp.a ../../htslib/src/libhts.a \
	-o ../wasi/build/modbam2bed.wasm $WASI_LDFLAGS -lz -lbz2 -llzma -lm
