#!/bin/bash

EM_NIM

# Nim dependencies: docopt from nimble, and hts-nim (Nim bindings to htslib) from ../hts-nim
nimble install -y docopt@0.7.1
git -C ../hts-nim apply ../../../bin/hts-nim-v0.3.32.patch

# Compile Nim to C to WebAssembly, linking biowasm's htslib statically instead of dlopen-ing libhts.so
nim c $EM_NIM_FLAGS -d:release \
    --path:../hts-nim/src \
    --dynlibOverride:hts \
    --passL:"../../htslib/src/libhts.a -llzma $LDFLAGS_LZMA" \
    --passL:"$EM_FLAGS -O2 -s USE_BZIP2=1 -s ERROR_ON_UNDEFINED_SYMBOLS=0" \
    --passL:"--preload-file tests/ovl.bam@/mosdepth/tests/ovl.bam --preload-file tests/ovl.bam.bai@/mosdepth/tests/ovl.bam.bai" \
    -o:../build/mosdepth.js \
    mosdepth.nim
