#!/bin/bash

# fastp 1.x reads .gz with ISA-L, writes .gz with libdeflate, and uses Highway for SIMD
curl -L https://github.com/intel/isa-l/archive/refs/tags/v2.32.1.tar.gz | tar -xz
curl -L https://github.com/ebiggers/libdeflate/archive/refs/tags/v1.27.tar.gz | tar -xz
curl -L https://github.com/google/highway/archive/refs/tags/1.4.0.tar.gz | tar -xz

# arch=noarch: ISA-L's C code instead of its x86/ARM assembly
make -C isa-l-2.32.1 -f Makefile.unx -j4 arch=noarch lib CC=$CC AR=$AR
mkdir include
cp -r isa-l-2.32.1/include include/isa-l

cmake -S libdeflate-1.27 -B libdeflate-1.27/build-wasi $WASI_CMAKE_FLAGS -DLIBDEFLATE_BUILD_SHARED_LIB=OFF -DLIBDEFLATE_BUILD_GZIP=OFF
make -C libdeflate-1.27/build-wasi -j4

cmake -S highway-1.4.0 -B highway-1.4.0/build-wasi $WASI_CMAKE_FLAGS -DBUILD_SHARED_LIBS=OFF -DHWY_ENABLE_TESTS=OFF -DHWY_ENABLE_EXAMPLES=OFF -DHWY_ENABLE_CONTRIB=OFF -DHWY_ENABLE_INSTALL=OFF
make -C highway-1.4.0/build-wasi -j4 hwy

make -j4 CXX=$CXX \
	CXXFLAGS="-std=c++11 -O3 -I. -Iinclude -Ilibdeflate-1.27 -Ihighway-1.4.0 $WASI_CFLAGS" \
	LD_FLAGS="isa-l-2.32.1/bin/isa-l.a libdeflate-1.27/build-wasi/libdeflate.a highway-1.4.0/build-wasi/libhwy.a $WASI_LDFLAGS"
cp fastp ../wasi/build/fastp.wasm
