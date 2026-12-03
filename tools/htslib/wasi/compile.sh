#!/bin/bash

autoreconf -i
./configure $WASI_CONFIGURE_FLAGS CFLAGS="-O2" CPPFLAGS="$WASI_CFLAGS" LDFLAGS="$WASI_LDFLAGS" \
	--disable-libcurl --disable-gcs --disable-s3 --disable-plugins
make -j4 libhts.a tabix htsfile bgzip AR=$AR RANLIB=$RANLIB

cp tabix ../wasi/build/tabix.wasm
cp htsfile ../wasi/build/htsfile.wasm
cp bgzip ../wasi/build/bgzip.wasm
