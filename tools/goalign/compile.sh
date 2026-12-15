#!/bin/bash

set -e

EM_GO

GOOS=wasip1 GOARCH=wasm go build -trimpath -ldflags="-s -w -X github.com/evolbioinfo/goalign/version.Version=$BRANCH" -o goalign.wasm .
"$(em-config BINARYEN_ROOT)/bin/wasm-opt" -Oz --enable-sign-ext --enable-nontrapping-float-to-int --enable-bulk-memory \
    goalign.wasm -o ../build/goalign.wasm

echo "int main() { return 0; }" | emcc -x c - \
    -o ../build/goalign.js \
    -O2 \
    $EM_FLAGS \
    $EM_FLAGS_GO
