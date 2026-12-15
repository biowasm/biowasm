#!/bin/bash

cd src/cpp
$CC -c bgzf.c -O2 $WASI_CFLAGS
$CXX *.cpp bgzf.o -o ../../../wasi/build/vcftools.wasm -O2 -std=c++14 -DPACKAGE_VERSION="\"${BRANCH#v}\"" -include wasi-extras.h $WASI_CFLAGS $WASI_LDFLAGS -lz
