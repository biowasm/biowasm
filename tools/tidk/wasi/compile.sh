#!/bin/bash
set -e

# Same patches as the browser build: both run everything on one thread, without network
git apply ../patches/$BRANCH.patch
mkdir target
curl -sSfL https://static.crates.io/crates/mmft/mmft-0.6.2.crate | tar -xz -C target
git apply --directory=target ../patches/dependencies.patch

WASI_RUST
cargo build --release --locked --target wasm32-wasip1 -j4 --config "patch.crates-io.mmft.path='target/mmft-0.6.2'"
cp target/wasm32-wasip1/release/tidk.wasm ../wasi/build/
