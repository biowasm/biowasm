#!/bin/bash

set -e

EM_GO

mkdir -p test
cp example/{query.vcf.gz,exac.vcf.gz,exac.vcf.gz.tbi,fitcons.bed.gz,fitcons.bed.gz.tbi,custom.lua} test/

GOOS=wasip1 GOARCH=wasm go build -trimpath -ldflags="-s -w" -o vcfanno.wasm .
"$(em-config BINARYEN_ROOT)/bin/wasm-opt" -Oz --enable-sign-ext --enable-nontrapping-float-to-int --enable-bulk-memory \
    vcfanno.wasm -o ../build/vcfanno.wasm

echo "int main() { return 0; }" | emcc -x c - \
    -o ../build/vcfanno.js \
    -O2 \
    $EM_FLAGS \
    $EM_FLAGS_WASI \
    --preload-file test@/vcfanno/test
