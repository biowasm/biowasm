#!/bin/bash

set -e

EM_GO

GOOS=wasip1 GOARCH=wasm go build -trimpath -ldflags="-s -w" -o csvtk.wasm ./csvtk
"$(em-config BINARYEN_ROOT)/bin/wasm-opt" -Oz --enable-sign-ext --enable-nontrapping-float-to-int --enable-bulk-memory \
    csvtk.wasm -o ../build/csvtk.wasm

echo "int main() { return 0; }" | emcc -x c - \
    -o ../build/csvtk.js \
    -O2 \
    $EM_FLAGS \
    $EM_FLAGS_GO
