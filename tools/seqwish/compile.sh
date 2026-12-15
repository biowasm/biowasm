#!/bin/bash

set -e

EM_RUST

# ragc (the .agc reader) also builds as a C library, which Emscripten cannot link: build against a copy patched to skip it
mkdir -p vendor/ragc
curl -sSfL https://github.com/AndreaGuarracino/ragc/archive/c2d7ac2f40b80bab7b17b3c038f755f061dd5593.tar.gz | tar -xz -C vendor/ragc --strip-components=1
git apply --directory=vendor ../patches/dependencies.patch

# Not --locked: the patches take sucds out of Cargo.lock and point ragc at the copy
export RUSTFLAGS=$(EM_RUST_FLAGS -sDEFAULT_TO_CXX)
cargo build --config "patch.'https://github.com/AndreaGuarracino/ragc'.ragc-core.path='vendor/ragc/ragc-core'" --release --target wasm32-unknown-emscripten -j4
cp target/wasm32-unknown-emscripten/release/seqwish.{js,wasm} ../build/
