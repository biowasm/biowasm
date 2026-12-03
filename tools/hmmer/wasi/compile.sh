#!/bin/bash
set -e

# HMMER's build expects Easel at ./easel, so copy it in from the repo next door
cp -r ../easel easel
rm -rf easel/.git
patch -s -p1 -d easel -i ../../wasi/patches/easel-0.49.patch

# These macros write the x86 MXCSR register, which WebAssembly doesn't have
sed -i 's/AC_DEFINE(\[HAVE_FLUSH_ZERO_MODE\], 1, \[[^]]*\])/:/; s/AC_DEFINE(\[HAVE_DENORMALS_ZERO_MODE\], 1, \[[^]]*\])/:/' configure.ac easel/configure.ac
autoconf
( cd easel && autoconf )

# -D__unix__: Easel only knows how to read the clock on Windows and Unix
# ac_cv_func_times=no: WASI's times() counts in nanoseconds, which Easel would report as days of CPU time
./configure --host=none-none-none --enable-sse --disable-threads --disable-mpi ac_cv_func_times=no \
	CFLAGS="-O3 -D__unix__ $WASI_SIMD_CFLAGS $WASI_CFLAGS" LDFLAGS="$WASI_LDFLAGS"
make -j4 -C easel libeasel.a
make -j4 -C libdivsufsort libdivsufsort.a
make -j4 -C src hmmsearch hmmbuild phmmer hmmalign

for program in hmmsearch hmmbuild phmmer hmmalign; do
	cp src/$program ../wasi/build/$program.wasm
done
