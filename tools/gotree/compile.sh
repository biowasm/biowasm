#!/bin/bash

set -e

EM_GO

GOOS=wasip1 GOARCH=wasm go build -trimpath -ldflags="-s -w -X github.com/evolbioinfo/gotree/cmd.Version=$BRANCH" -o gotree.wasm .
"$(em-config BINARYEN_ROOT)/bin/wasm-opt" -Oz --enable-sign-ext --enable-nontrapping-float-to-int --enable-bulk-memory \
    gotree.wasm -o ../build/gotree.wasm

echo "int main() { return 0; }" | emcc -x c - \
    -o ../build/gotree.js \
    -O2 \
    $EM_FLAGS \
    $EM_FLAGS_GO
