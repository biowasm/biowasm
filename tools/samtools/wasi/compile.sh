#!/bin/bash

autoreconf -i -Wno-syntax
./configure $WASI_CONFIGURE_FLAGS CFLAGS="-O2" CPPFLAGS="$WASI_CFLAGS" LDFLAGS="$WASI_LDFLAGS" \
	--without-curses --with-htslib=../../htslib/src
make -j4 samtools AR=$AR RANLIB=$RANLIB

cp samtools ../wasi/build/samtools.wasm
