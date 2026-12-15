#!/bin/bash

set -e

EM_RUST

# needletail also builds as a C library, which Emscripten cannot link: build against a copy patched to skip it
mkdir vendor
curl -sSfL https://static.crates.io/crates/needletail/needletail-0.7.3.crate | tar -xz -C vendor
git apply --directory=vendor ../patches/dependencies.patch

# Not --locked: the patches take memmap out of Cargo.lock and point needletail at the copy
export RUSTFLAGS=$(EM_RUST_FLAGS -sDEFAULT_TO_CXX)
cargo build --config "patch.crates-io.needletail.path='vendor/needletail-0.7.3'" --release --target wasm32-unknown-emscripten -p finch_cli --bin finch -j4
cp target/wasm32-unknown-emscripten/release/finch.{js,wasm} ../build/
