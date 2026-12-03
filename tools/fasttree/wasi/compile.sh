#!/bin/bash

$CC FastTree.c -o ../wasi/build/fasttree.wasm -O3 -finline-functions -funroll-loops $WASI_CFLAGS $WASI_LDFLAGS -lm
