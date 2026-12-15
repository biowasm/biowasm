#!/bin/bash

set -e

EM_RUST

# rand picks its generators by pointer width: patch a copy, so --seed gives the same reads as a native build
mkdir target
curl -sSfL https://static.crates.io/crates/rand/rand-0.8.5.crate | tar -xz -C target
git apply --directory=target ../patches/dependencies.patch

export RUSTFLAGS=$(EM_RUST_FLAGS -sDEFAULT_TO_CXX)
cargo build --release --locked --target wasm32-unknown-emscripten -j4 --config "patch.crates-io.rand.path='target/rand-0.8.5'"
cp target/wasm32-unknown-emscripten/release/fq.{js,wasm} ../build/
