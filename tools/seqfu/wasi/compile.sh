#!/bin/bash
set -e

EM_NIM
nimble install -y regex@0.27.0 checksums@0.2.2 docopt@0.7.1 terminaltables@0.1.1 readfx@0.9.0 iterutils@0.4 \
    argparse@4.0.2 colorize@0.2.0 zip@0.3.1 illwill@0.2.0 malebolgia@1.3.2 tableview@0.6.0

# Same changes as the browser build
sed -i 's/{.cdecl, dynlib: libc,/{.cdecl, header: "<string.h>",/' nimble/pkgs2/readfx-*/readfx/nimklib.nim
cp ../nothreads/config.nims src/

# WASI has no terminals: ../wasi/termios.h and TIOCGWINSZ let the code that asks about one compile
nim c $WASI_NIM_FLAGS -d:NimblePkgVersion=${BRANCH#v} -d:readfxGzfastThreads=1 \
    --passC:"$WASI_CFLAGS -I$PWD/../wasi -DTIOCGWINSZ=0" \
    --passL:"$WASI_LDFLAGS" \
    -o:../wasi/build/seqfu.wasm \
    src/sfu.nim
