#!/bin/bash

set -e

EM_RUST

# Not --locked: upstream has no Cargo.lock
export RUSTFLAGS=$(EM_RUST_FLAGS -sDEFAULT_TO_CXX)
cargo build --release --target wasm32-unknown-emscripten -j4
cp target/wasm32-unknown-emscripten/release/panacus.{js,wasm} ../build/
