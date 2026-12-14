#!/bin/bash

EM_NIM

# BLAS and LAPACK for "somalier ancestry", built without Fortran. OpenBLAS's WebAssembly kernels use SIMD
make -C ../openblas -j4 libs netlib TARGET=WASM128_GENERIC HOSTCC=gcc CC=emcc AR=emar RANLIB=emranlib NUM_THREADS=1 NOFORTRAN=1

# Nim dependencies from nimble; hts-nim (Nim bindings to htslib) and slivar are in ../hts-nim and ../slivar
nimble install -y argparse@0.10.1 lapper@0.1.8 arraymancer@0.7.32 \
    https://github.com/brentp/pedfile@0.0.4 \
    https://github.com/brentp/hileup@0.1.0 \
    https://github.com/brentp/nim-minizip@0.0.11 \
    https://github.com/brentp/zip@#5909fc608d8b6a5f85d6add8f30249f694a362d1
git -C ../hts-nim apply ../../../bin/hts-nim-v0.3.32.patch

# Link htslib, zlib and OpenBLAS statically instead of dlopen-ing them
nim c $EM_NIM_FLAGS -d:release \
    --path:../hts-nim/src \
    --path:../slivar/src \
    --dynlibOverride:hts --dynlibOverride:z --dynlibOverride:openblas \
    --passL:"../../htslib/src/libhts.a ../openblas/libopenblas.a -llzma $LDFLAGS_LZMA" \
    --passC:"-Dsgetrf_=sgetrf_void -Dslaswp_=slaswp_void" --passL:../lapack-void.c \
    --passL:"$EM_FLAGS -O2 -s USE_BZIP2=1 -s ERROR_ON_UNDEFINED_SYMBOLS=0" \
    --passL:"--preload-file ../wasi/examples/$BRANCH.vcf.gz@/somalier/family.vcf.gz --preload-file ../wasi/examples/$BRANCH.vcf.gz.tbi@/somalier/family.vcf.gz.tbi" \
    --passL:"--preload-file ../wasi/examples/$BRANCH.fa@/somalier/ref.fa --preload-file ../wasi/examples/$BRANCH.fa.fai@/somalier/ref.fa.fai" \
    --passL:"--preload-file ../wasi/examples/$BRANCH.sites.vcf@/somalier/sites.vcf" \
    -o:../build/somalier.js \
    src/somalier.nim
