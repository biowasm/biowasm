#!/bin/bash
set -e

WASI_RUST
cargo build --release --locked --target wasm32-wasip1 -j4
cp target/wasm32-wasip1/release/polypolish.wasm ../wasi/build/
