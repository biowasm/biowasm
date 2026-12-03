#!/bin/bash

# definedForAll: replaces the Makefile's own flags, where -Werror stops on warnings that newer compilers add
make build_lastz CC=$CC definedForAll="$WASI_CFLAGS" LDFLAGS="$WASI_LDFLAGS"

cp src/lastz ../wasi/build/lastz.wasm
cp src/lastz_D ../wasi/build/lastz_D.wasm
