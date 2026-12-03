#!/bin/bash

$CXX -O3 -std=c++14 -funroll-loops $WASI_CFLAGS -DVERSION_NUMBER=\"$(cat VERSION.txt)\" -Isrc \
	src/TN93.cpp src/stringBuffer.cc src/tn93_shared.cc src/argparse.cpp \
	-o ../wasi/build/tn93.wasm $WASI_LDFLAGS
