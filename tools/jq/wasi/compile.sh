#!/bin/bash

sudo apt-get install -y libtool
autoreconf -fi
./configure $WASI_CONFIGURE_FLAGS --with-oniguruma=builtin --disable-maintainer-mode --disable-docs --disable-shared \
	CFLAGS="-O2 $WASI_CFLAGS" LDFLAGS="$WASI_LDFLAGS"
make

cp jq ../wasi/build/jq.wasm
