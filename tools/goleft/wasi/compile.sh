#!/bin/bash
set -e

# Go builds WASI itself, so this is the browser build's .wasm before wasm-opt, with the same patch
EM_GO
go mod vendor
git apply ../patches/dependencies-$BRANCH.patch
GOOS=wasip1 GOARCH=wasm go build -trimpath -ldflags="-s -w" -o ../wasi/build/goleft.wasm ./cmd/goleft
