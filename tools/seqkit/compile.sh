#!/bin/bash

set -e

EM_GO

go mod vendor
git apply ../patches/dependencies-v2.14.0.patch

GOOS=wasip1 GOARCH=wasm go build -trimpath -ldflags="-s -w" -o seqkit.wasm ./seqkit
"$(em-config BINARYEN_ROOT)/bin/wasm-opt" -Oz --enable-sign-ext --enable-nontrapping-float-to-int --enable-bulk-memory \
    seqkit.wasm -o ../build/seqkit.wasm

echo "int main() { return 0; }" | emcc -x c - \
    -o ../build/seqkit.js \
    -O2 \
    $EM_FLAGS \
    $EM_FLAGS_WASI
