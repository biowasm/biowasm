#!/bin/bash

make -C algo ../vidjil-algo CXX=$CXX CXXFLAGS="-std=c++11 -O2 -DNDEBUG -include sys/types.h -include cmath $WASI_CFLAGS" LDFLAGS="$WASI_LDFLAGS"
cp vidjil-algo ../wasi/build/vidjil-algo.wasm
