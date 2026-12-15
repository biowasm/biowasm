#!/bin/bash

set -e

EM_GO

go mod vendor
git apply ../patches/dependencies-v0.2.6.patch

mkdir -p test
cp indexcov/test-data/sample_issue_27_0001.bam{,.bai} test/

GOOS=wasip1 GOARCH=wasm go build -trimpath -ldflags="-s -w" -o goleft.wasm ./cmd/goleft
"$(em-config BINARYEN_ROOT)/bin/wasm-opt" -Oz --enable-sign-ext --enable-nontrapping-float-to-int --enable-bulk-memory \
    goleft.wasm -o ../build/goleft.wasm

echo "int main() { return 0; }" | emcc -x c - \
    -o ../build/goleft.js \
    -O2 \
    $EM_FLAGS \
    $EM_FLAGS_GO \
    --preload-file test@/goleft/test
