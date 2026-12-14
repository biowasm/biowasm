#!/bin/bash

EM_NIM

# With a nimble.lock, Nim ignores the packages that nimble installs
rm nimble.lock

# Nim dependencies from nimble, and hts-nim (Nim bindings to htslib) from ../hts-nim
nimble install -y argparse@0.10.1 lapper@0.1.8 \
    https://github.com/brentp/pedfile@0.0.4 \
    https://github.com/brentp/nim-minizip@0.0.11 \
    https://github.com/brentp/duktape-nim@#d5e98716b8218c44933fe5b4c57f52c69c7a27ba
git -C ../hts-nim apply ../../../bin/hts-nim-v0.3.32.patch

nim c $EM_NIM_FLAGS -d:release \
    --path:../hts-nim/src \
    --dynlibOverride:hts \
    --passL:"../../htslib/src/libhts.a -llzma $LDFLAGS_LZMA" \
    --passL:"$EM_FLAGS -O2 -s USE_BZIP2=1 -s ERROR_ON_UNDEFINED_SYMBOLS=0" \
    -o:../build/slivar.js \
    src/slivar.nim
