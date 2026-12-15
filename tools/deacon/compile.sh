#!/bin/bash

set -e

# parking_lot 0.13 needs Rust 1.95: rustup installs it and adds the target to it
export RUSTUP_TOOLCHAIN=1.95.0
EM_RUST

# Two dependencies need changes: rapidhash gets a patched copy, sucds a stand-in (both in dependencies.patch)
mkdir vendor
curl -sSfL https://static.crates.io/crates/rapidhash/rapidhash-4.5.1.crate | tar -xz -C vendor
git apply --directory=vendor ../patches/dependencies.patch

# deacon's minimizer code is written for SIMD, here WebAssembly's (no fallback for browsers without it)
export RUSTFLAGS="-Ctarget-feature=+simd128 $(EM_RUST_FLAGS)"
# Not --locked: the patched crates are no longer the ones in Cargo.lock. No "fetch" feature: it downloads indexes
cargo build --release --target wasm32-unknown-emscripten --no-default-features --features cli,xz -j4 \
	--config "patch.crates-io.rapidhash.path='vendor/rapidhash-4.5.1'" \
	--config "patch.crates-io.sucds.path='vendor/sucds-0.9.1'"
cp target/wasm32-unknown-emscripten/release/deacon.{js,wasm} ../build/
