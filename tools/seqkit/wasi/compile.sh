#!/bin/bash
set -e

# Go builds WASI itself, so this is the browser build's seqkit.wasm, with the same patches
git apply ../patches/$BRANCH.patch
EM_GO
go mod vendor
git apply ../patches/dependencies-$BRANCH.patch
GOOS=wasip1 GOARCH=wasm go build -trimpath -ldflags="-s -w" -o ../wasi/build/seqkit.wasm ./seqkit
