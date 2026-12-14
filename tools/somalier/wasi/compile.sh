#!/bin/bash
set -e

# Same patch as the browser build
git -C ../hts-nim apply ../../../bin/hts-nim-v0.3.32.patch

EM_NIM

# BLAS and LAPACK for "somalier ancestry", built without Fortran. OpenBLAS's WebAssembly kernels use SIMD.
# It only knows WebAssembly as Emscripten, and includes sys/ipc.h, which WASI lacks, without needing it
mkdir ../openblas/sys && touch ../openblas/sys/ipc.h
make -C ../openblas -j4 libs netlib TARGET=WASM128_GENERIC HOSTCC=gcc CC="$CC -D__EMSCRIPTEN__ -DNO_SYSV_IPC -I$PWD/../openblas $WASI_CFLAGS" AR=$AR RANLIB=$RANLIB NUM_THREADS=1 NOFORTRAN=1

nimble install -y argparse@0.10.1 lapper@0.1.8 arraymancer@0.7.32 \
    https://github.com/brentp/pedfile@0.0.4 \
    https://github.com/brentp/hileup@0.1.0 \
    https://github.com/brentp/nim-minizip@0.0.11 \
    https://github.com/brentp/zip@#5909fc608d8b6a5f85d6add8f30249f694a362d1

nim c $WASI_NIM_FLAGS -d:release \
    --path:../hts-nim/src \
    --path:../slivar/src \
    --dynlibOverride:hts --dynlibOverride:z --dynlibOverride:openblas \
    --passC:"$WASI_CFLAGS" \
    --passC:"-Dsgetrf_=sgetrf_void -Dslaswp_=slaswp_void" --passL:../lapack-void.c \
    --passL:"../../htslib/src/libhts.a ../openblas/libopenblas.a -lz -lbz2 -llzma $WASI_LDFLAGS" \
    -o:../wasi/build/somalier.wasm \
    src/somalier.nim
