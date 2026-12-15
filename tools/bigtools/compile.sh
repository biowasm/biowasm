#!/bin/bash

set -e

EM_RUST

export RUSTFLAGS=$(EM_RUST_FLAGS -sDEFAULT_TO_CXX)
# Without the default "remote" feature (bigWigs over HTTP): there is no network here, and it needs a TLS stack
cargo build --release --locked --target wasm32-unknown-emscripten -j4 -p bigtools --bin bigtools --no-default-features --features cli
cp target/wasm32-unknown-emscripten/release/bigtools.{js,wasm} ../build/
