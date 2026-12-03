#!/bin/bash

make ../wasi/build/bedtools BIN_DIR=../wasi/build CXX=$CXX CC=$CC AR=$AR RANLIB=$RANLIB \
	BT_CXXFLAGS="-w -O2 -std=c++11 -include iterator $WASI_CFLAGS" CFLAGS="-O2 $WASI_CFLAGS" \
	BT_LIBS="-lz -lbz2 -llzma -lm" BT_LDFLAGS="$WASI_LDFLAGS"
mv ../wasi/build/bedtools ../wasi/build/bedtools.wasm
