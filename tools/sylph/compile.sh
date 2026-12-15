#!/bin/bash

set -e

EM_RUST

# Four dependencies need small changes: unpack those crates, patch them, and build against the copies
cargo fetch --locked --target wasm32-unknown-emscripten
mkdir vendor
VENDORED=()
for crate in needletail-0.5.1 rand-0.8.7 rayon-core-1.13.0 simple_logger-3.0.0; do
	tar -xzf ~/.cargo/registry/cache/*/$crate.crate -C vendor
	VENDORED+=(--config "patch.crates-io.${crate%-*}.path='vendor/$crate'")
done
git apply --directory=vendor ../patches/dependencies.patch

# Emscripten's Rust standard library only comes with unwinding panics, and sylph asks for aborting ones
export RUSTFLAGS=$(EM_RUST_FLAGS -sDEFAULT_TO_CXX)
# Not --locked: the patched crates are no longer the ones in Cargo.lock
cargo build "${VENDORED[@]}" --config 'profile.release.panic="unwind"' --release --target wasm32-unknown-emscripten -j4
cp target/wasm32-unknown-emscripten/release/sylph.{js,wasm} ../build/
