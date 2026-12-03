#!/bin/bash

FLAGS="-std=c++17 -O3 $WASI_CFLAGS $WASI_LDFLAGS"
$CXX src/astral.cpp        -o ../wasi/build/astral.wasm      $FLAGS
$CXX src/astral-pro.cpp    -o ../wasi/build/astral-pro.wasm  $FLAGS
$CXX src/astral-hybrid.cpp -o ../wasi/build/wastral.wasm     $FLAGS
$CXX src/caster-site.cpp   -o ../wasi/build/caster-site.wasm $FLAGS
$CXX src/caster-pair.cpp   -o ../wasi/build/caster-pair.wasm $FLAGS
