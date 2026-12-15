#!/bin/bash
set -e

# Go builds WASI itself, so this is the browser build's .wasm before wasm-opt, with the same patch
git apply ../patches/$BRANCH.patch
EM_GO
GOOS=wasip1 GOARCH=wasm go build -trimpath -ldflags="-s -w -X github.com/evolbioinfo/goalign/version.Version=$BRANCH" -o ../wasi/build/goalign.wasm .
