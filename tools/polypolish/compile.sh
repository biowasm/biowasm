#!/bin/bash

set -e

EM_RUST

export RUSTFLAGS=$(EM_RUST_FLAGS -sDEFAULT_TO_CXX)
cargo build --release --locked --target wasm32-unknown-emscripten -j4
cp target/wasm32-unknown-emscripten/release/polypolish.{js,wasm} ../build/
