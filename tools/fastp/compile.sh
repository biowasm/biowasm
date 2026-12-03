#!/bin/bash

cp ../data/NA12878.fastq.gz testdata/

if [[ "$BRANCH" == "v0.20.1" ]]; then
	# Set `DYNAMIC_ZLIB` so we don't use the zlib included in the repo, which
	# otherwise causes the warning:
	#   wasm-ld: warning: function signature mismatch: gzoffset
	#   >>> defined as (i32) -> i32 in ./obj/fastqreader.o
	#   >>> defined as (i32) -> i64 in /emsdk/upstream/emscripten/cache/sysroot/lib/wasm32-emscripten/libz.a(gzlib.c.o)
	# As a result, fastp will crash if you run it on a .fastq.gz file.
	emmake make \
		TARGET="../build/fastp.js" \
		CXXFLAGS="-std=c++11 -O3 -DDYNAMIC_ZLIB -s USE_ZLIB=1" \
		LIBS="-s USE_ZLIB=1 $EM_FLAGS --preload-file testdata@/fastp/testdata"
	exit
fi

# fastp 1.x reads .gz with ISA-L, writes .gz with libdeflate, and uses Highway for SIMD
curl -L https://github.com/intel/isa-l/archive/refs/tags/v2.32.1.tar.gz | tar -xz
curl -L https://github.com/ebiggers/libdeflate/archive/refs/tags/v1.27.tar.gz | tar -xz
curl -L https://github.com/google/highway/archive/refs/tags/1.4.0.tar.gz | tar -xz

# arch=noarch: ISA-L's C code instead of its x86/ARM assembly
emmake make -C isa-l-2.32.1 -f Makefile.unx -j4 arch=noarch lib
mkdir include
cp -r isa-l-2.32.1/include include/isa-l

emcmake cmake -S libdeflate-1.27 -B libdeflate-1.27/build-wasm -DLIBDEFLATE_BUILD_SHARED_LIB=OFF -DLIBDEFLATE_BUILD_GZIP=OFF
emmake make -C libdeflate-1.27/build-wasm -j4

emcmake cmake -S highway-1.4.0 -B highway-1.4.0/build-wasm -DBUILD_SHARED_LIBS=OFF -DHWY_ENABLE_TESTS=OFF -DHWY_ENABLE_EXAMPLES=OFF -DHWY_ENABLE_CONTRIB=OFF -DHWY_ENABLE_INSTALL=OFF
emmake make -C highway-1.4.0/build-wasm -j4 hwy

emmake make -j4 \
	TARGET="../build/fastp.js" \
	CXXFLAGS="-std=c++11 -O3 -I. -Iinclude -Ilibdeflate-1.27 -Ihighway-1.4.0" \
	LD_FLAGS="-O3 isa-l-2.32.1/bin/isa-l.a libdeflate-1.27/build-wasm/libdeflate.a highway-1.4.0/build-wasm/libhwy.a $EM_FLAGS --preload-file testdata@/fastp/testdata"
