#!/bin/bash
set -e

# Same patch as the browser build
git -C ../hts-nim apply ../../../bin/hts-nim-v0.3.32.patch

EM_NIM
nimble install -y kmer@0.2.6 itertools@0.4.0 argparse@0.10.1 msgpack4nim@0.4.4 lapper@0.1.8

nim c $WASI_NIM_FLAGS \
    --path:../hts-nim/src \
    --dynlibOverride:hts \
    --passC:"$WASI_CFLAGS" \
    --passL:"../../htslib/src/libhts.a -lz -lbz2 -llzma $WASI_LDFLAGS" \
    -o:../wasi/build/strling.wasm \
    src/strling.nim
