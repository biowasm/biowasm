#!/bin/bash
set -e

# Same patches as the browser build
git apply ../patches/$BRANCH.patch
git -C ../hts-nim apply ../../../bin/hts-nim-v0.3.32.patch

EM_NIM
nimble install -y docopt@0.7.1

nim c $WASI_NIM_FLAGS -d:release \
    --path:../hts-nim/src \
    --dynlibOverride:hts \
    --passC:"$WASI_CFLAGS" \
    --passL:"../../htslib/src/libhts.a -lz -lbz2 -llzma $WASI_LDFLAGS" \
    -o:../wasi/build/mosdepth.wasm \
    mosdepth.nim
