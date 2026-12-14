#!/bin/bash
set -e

# Same patch as the browser build
git -C ../hts-nim apply ../../../bin/hts-nim-v0.3.32.patch

EM_NIM

# With a nimble.lock, Nim ignores the packages that nimble installs
rm nimble.lock
nimble install -y argparse@0.10.1 lapper@0.1.8 \
    https://github.com/brentp/pedfile@0.0.4 \
    https://github.com/brentp/nim-minizip@0.0.11 \
    https://github.com/brentp/duktape-nim@#d5e98716b8218c44933fe5b4c57f52c69c7a27ba

# The JavaScript engine reports errors with setjmp/longjmp, which wasi-sdk builds on WebAssembly
# exception handling (wasmtime and Node have it)
nim c $WASI_NIM_FLAGS -d:release \
    --path:../hts-nim/src \
    --dynlibOverride:hts \
    --passC:"$WASI_CFLAGS -mllvm -wasm-enable-sjlj -mllvm -wasm-use-legacy-eh=false" \
    --passL:"../../htslib/src/libhts.a -lz -lbz2 -llzma -lsetjmp $WASI_LDFLAGS" \
    -o:../wasi/build/slivar.wasm \
    src/slivar.nim
