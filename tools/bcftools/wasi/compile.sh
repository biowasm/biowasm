#!/bin/bash

autoreconf -i
./configure $WASI_CONFIGURE_FLAGS CFLAGS="-O2" CPPFLAGS="$WASI_CFLAGS" LDFLAGS="$WASI_LDFLAGS" \
	--with-htslib=../../htslib/src
make -j4 bcftools AR=$AR RANLIB=$RANLIB

cp bcftools ../wasi/build/bcftools.wasm
