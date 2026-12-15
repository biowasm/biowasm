#!/bin/bash
set -e

# Same patch as the browser build: both run everything on one thread
git apply ../patches/$BRANCH.patch

WASI_RUST
# Not --locked: the patch takes ctrlc out of Cargo.lock. Autocycler asks for Rust 1.93 but 1.91 builds it
cargo build --release --ignore-rust-version --target wasm32-wasip1 -j4
cp target/wasm32-wasip1/release/autocycler.wasm ../wasi/build/
