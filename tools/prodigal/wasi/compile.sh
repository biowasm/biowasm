#!/bin/bash
set -e

# Same patch as the browser build
git apply ../patches/$BRANCH.patch

$CC *.c -o ../wasi/build/prodigal.wasm -O3 $WASI_CFLAGS $WASI_LDFLAGS -lz -lm
