#!/bin/bash

set -e

# rust-toolchain.toml pins the Rust version: rustup installs it and adds the target to it
EM_RUST

export RUSTFLAGS=$(EM_RUST_FLAGS -sDEFAULT_TO_CXX)
cargo build --release --locked --target wasm32-unknown-emscripten --bin ferro -j4
cp target/wasm32-unknown-emscripten/release/ferro.{js,wasm} ../build/
