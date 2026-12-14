#!/bin/bash

EM_NIM

nimble install -y regex@0.27.0 checksums@0.2.2 docopt@0.7.1 terminaltables@0.1.1 readfx@0.9.0 iterutils@0.4 \
    argparse@4.0.2 colorize@0.2.0 zip@0.3.1 illwill@0.2.0 malebolgia@1.3.2 tableview@0.6.0

# readfx gets memchr() by loading libc at run time; in WebAssembly it is linked in, so declare it from its header
sed -i 's/{.cdecl, dynlib: libc,/{.cdecl, header: "<string.h>",/' nimble/pkgs2/readfx-*/readfx/nimklib.nim

# WebAssembly builds have no threads: this config swaps the modules that start them for the stand-ins
# in ../nothreads, and readfxGzfastThreads=1 has .gz files read without worker threads
cp ../nothreads/config.nims src/

nim c $EM_NIM_FLAGS -d:NimblePkgVersion=${BRANCH#v} -d:readfxGzfastThreads=1 \
    --passL:"$EM_FLAGS -O2 -s ERROR_ON_UNDEFINED_SYMBOLS=0" \
    -o:../build/seqfu.js \
    src/sfu.nim
