#!/bin/bash

set -e

EM_RUST

# mmft reads gzip, BGZF and indexed files on several threads: patch a copy, so that one thread reads them through
mkdir target
curl -sSfL https://static.crates.io/crates/mmft/mmft-0.6.2.crate | tar -xz -C target
git apply --directory=target ../patches/dependencies.patch

export RUSTFLAGS=$(EM_RUST_FLAGS -sDEFAULT_TO_CXX)
cargo build --release --locked --target wasm32-unknown-emscripten -j4 --config "patch.crates-io.mmft.path='target/mmft-0.6.2'"
cp target/wasm32-unknown-emscripten/release/tidk.{js,wasm} ../build/
