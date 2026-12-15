#!/bin/bash
set -e

# Same patch as the browser build: neither has threads
git apply ../patches/$BRANCH.patch

WASI_RUST
cargo build --release --locked --target wasm32-wasip1 -j4 -p bigtools --bin bigtools --no-default-features --features cli
cp target/wasm32-wasip1/release/bigtools.wasm ../wasi/build/
