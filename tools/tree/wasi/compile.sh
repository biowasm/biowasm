#!/bin/bash

make CC="$CC $WASI_CFLAGS" LDFLAGS="$WASI_LDFLAGS"
cp tree ../wasi/build/tree.wasm
