#!/bin/bash

$CXX -O3 -std=c++14 -funroll-loops -include alloca.h $WASI_CFLAGS \
	-DVERSION_NUMBER=\"$(cat VERSION.txt)\" -DLIBRARY_PATH=\"/usr/local/share/cawlign\" -Isrc \
	src/alignment.cpp src/stringBuffer.cc src/tn93_shared.cc src/argparse.cpp src/cawlign.cpp src/configparser.cpp src/scoring.cpp \
	-o ../wasi/build/cawlign.wasm $WASI_LDFLAGS
