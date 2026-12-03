#!/bin/bash
set -e

PROGRAMS="cmalign cmbuild cmcalibrate cmemit cmfetch cmscan cmsearch cmstat cmconvert cmpress"

# Infernal's build expects Easel and HMMER in-tree, so copy them in from the repos next door
cp -r ../easel easel
cp -r ../hmmer hmmer
rm -rf easel/.git hmmer/.git
patch -s -p1 -d easel -i ../../wasi/patches/easel-infernal-1.1.5.patch
patch -s -p1 -d hmmer -i ../../wasi/patches/hmmer-infernal-1.1.5.patch
autoconf

# -D__unix__: Easel only knows how to read the clock on Windows and Unix
# ac_cv_func_times=no: WASI's times() counts in nanoseconds, which Easel would report as days of CPU time
./configure --host=none-none-none --enable-sse --disable-threads --disable-mpi ac_cv_func_times=no \
	CFLAGS="-O3 -D__unix__ $WASI_SIMD_CFLAGS $WASI_CFLAGS" LDFLAGS="$WASI_LDFLAGS"
make -j4 -C easel libeasel.a
make -j4 -C hmmer/libdivsufsort libdivsufsort.a
make -j4 -C hmmer/src libhmmer.a
make -j4 -C src $PROGRAMS

for program in $PROGRAMS; do
	cp src/$program ../wasi/build/$program.wasm
done
