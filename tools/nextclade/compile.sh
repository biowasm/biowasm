#!/bin/bash

set -e

# rust-toolchain.toml pins the Rust version: rustup installs it and adds the target to it
EM_RUST

# The URL of the dataset server is read from .env at compile time; this is the one releases use
echo "DATA_FULL_DOMAIN=https://data.clades.nextstrain.org/v3" > .env

# Not --locked: the patch removes reqwest, so its dependencies leave Cargo.lock
export RUSTFLAGS=$(EM_RUST_FLAGS)
cargo build --release --target wasm32-unknown-emscripten -p nextclade-cli --bin nextclade -j4
cp target/wasm32-unknown-emscripten/release/nextclade.{js,wasm} ../build/
