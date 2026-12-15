#!/bin/bash

set -e

EM_GO

GOOS=wasip1 GOARCH=wasm go build -trimpath -ldflags="-s -w" -o gofasta.wasm .
"$(em-config BINARYEN_ROOT)/bin/wasm-opt" -Oz --enable-sign-ext --enable-nontrapping-float-to-int --enable-bulk-memory \
    gofasta.wasm -o ../build/gofasta.wasm

echo "int main() { return 0; }" | emcc -x c - \
    -o ../build/gofasta.js \
    -O2 \
    $EM_FLAGS \
    $EM_FLAGS_GO
