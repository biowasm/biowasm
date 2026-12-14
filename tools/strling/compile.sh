#!/bin/bash

EM_NIM

# Nim dependencies from nimble, and hts-nim (Nim bindings to htslib) from ../hts-nim
nimble install -y kmer@0.2.6 itertools@0.4.0 argparse@0.10.1 msgpack4nim@0.4.4 lapper@0.1.8
git -C ../hts-nim apply ../../../bin/hts-nim-v0.3.32.patch

nim c $EM_NIM_FLAGS \
    --path:../hts-nim/src \
    --dynlibOverride:hts \
    --passL:"../../htslib/src/libhts.a -llzma $LDFLAGS_LZMA" \
    --passL:"$EM_FLAGS -O2 -s USE_BZIP2=1 -s ERROR_ON_UNDEFINED_SYMBOLS=0" \
    --passL:"--preload-file ../wasi/examples/$BRANCH.bam@/strling/sample.bam --preload-file ../wasi/examples/$BRANCH.bam.bai@/strling/sample.bam.bai" \
    --passL:"--preload-file ../wasi/examples/$BRANCH.fa@/strling/ref.fa --preload-file ../wasi/examples/$BRANCH.fa.fai@/strling/ref.fa.fai" \
    -o:../build/strling.js \
    src/strling.nim
