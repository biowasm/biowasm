#!/bin/bash

# The release has ./configure ready-made
curl -sSfL https://github.com/mummer4/mummer/releases/download/v4.0.0rc1/mummer-4.0.0rc1.tar.gz | tar -xz
cd mummer-4.0.0rc1
./configure --host=none-none-none --disable-openmp --disable-shared \
	CFLAGS="-O2 $WASI_CFLAGS" CXXFLAGS="-std=c++0x -O2 -include type_traits $WASI_CFLAGS" LDFLAGS="$WASI_LDFLAGS"

# No threads: run the alignment in the main thread
sed -i '152,156s/.*//' ./src/umd/nucmer_main.cc
sed -i 's/th.join();/query_thread(aligner.get(), \&parser, \&output, \&args);/' ./src/umd/nucmer_main.cc
make nucmer

cp nucmer ../../wasi/build/nucmer.wasm
