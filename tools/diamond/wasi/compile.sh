#!/bin/bash
set -e

SYSROOT=/opt/wasi-sdk/share/wasi-sysroot
cmake -S . -B build $WASI_CMAKE_FLAGS -DCMAKE_BUILD_TYPE=Release \
	-DZLIB_LIBRARY=$SYSROOT/lib/wasm32-wasip1/libz.a -DZLIB_INCLUDE_DIR=$SYSROOT/include/wasm32-wasip1 \
	-DSQLite3_LIBRARY=$SYSROOT/lib/wasm32-wasip1/libsqlite3.a \
	-DX86=OFF -DARM=OFF -DAARCH64=OFF -DCROSS_COMPILE=ON -DHAVE_SYSINFO=0 -DWASM_SIMD=ON \
	-DCMAKE_CXX_FLAGS="-O3 -DNDEBUG -D__unix__ -include cstdlib -include wasi-extras.h $WASI_CFLAGS $WASI_EXCEPTIONS_CFLAGS" \
	-DCMAKE_EXE_LINKER_FLAGS="$WASI_LDFLAGS $WASI_EXCEPTIONS_LDFLAGS"
make -C build -j4 diamond

cp build/diamond ../wasi/build/diamond.wasm
