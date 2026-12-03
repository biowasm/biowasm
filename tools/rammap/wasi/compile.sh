#!/bin/bash
set -e

WASI_RUST
RUSTFLAGS="-Ctarget-feature=+simd128" cargo build --release --locked --target wasm32-wasip1 -p rammap --bin rammap --no-default-features
cp target/wasm32-wasip1/release/rammap.wasm ../wasi/build/
