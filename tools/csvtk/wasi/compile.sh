#!/bin/bash
set -e

EM_GO
GOOS=wasip1 GOARCH=wasm go build -trimpath -ldflags="-s -w" -o ../wasi/build/csvtk.wasm ./csvtk
