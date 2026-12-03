#!/bin/bash

# -k: carry on past the library's files that need OpenSSL, libpng or other programs, which these tools don't use
cd src/lib/
make -k -j4 CC="$CC $WASI_CFLAGS" COPT=-O2
$AR rcs jkweb.a *.o

cd ../utils/
for TOOL in bigBedToBed bigBedInfo bigWigToWig bigWigInfo; do
	$CC -O2 -o ../../../wasi/build/$TOOL.wasm $TOOL/$TOOL.c ../lib/jkweb.a \
		-std=c99 -I../inc -I../htslib -D_GNU_SOURCE $WASI_CFLAGS $WASI_LDFLAGS -lz -lm
done
