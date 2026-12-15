#!/bin/bash
set -e

# Same patch as the browser build: both run on one thread, without network
git apply ../patches/$BRANCH.patch

# rust-toolchain.toml pins the Rust version: rustup installs it and adds the target to it
WASI_RUST
cargo build --release --locked --target wasm32-wasip1 --bin ferro -j4
cp target/wasm32-wasip1/release/ferro.wasm ../wasi/build/
