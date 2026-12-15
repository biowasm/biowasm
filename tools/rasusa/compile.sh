#!/bin/bash

set -e

EM_RUST

# needletail also builds as a C library, which Emscripten cannot link: build against a copy patched to skip it
mkdir vendor
curl -sSfL https://static.crates.io/crates/needletail/needletail-0.5.1.crate | tar -xz -C vendor
git apply --directory=vendor ../patches/dependencies.patch

# Not --locked: Cargo.lock has to point needletail at the copy
export RUSTFLAGS=$(EM_RUST_FLAGS -sDEFAULT_TO_CXX)
cargo build --config "patch.crates-io.needletail.path='vendor/needletail-0.5.1'" --release --target wasm32-unknown-emscripten -j4
cp target/wasm32-unknown-emscripten/release/rasusa.{js,wasm} ../build/
