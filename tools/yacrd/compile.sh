#!/bin/bash

set -e

EM_RUST

# Two dependencies need small changes: unpack those crates, patch them, and build against the copies.
# rustc-hash hashes by pointer width, which changes the order of the reads in the report; sled's changes are for WASI
mkdir vendor
VENDORED=()
for crate in rustc-hash-1.1.0 sled-0.34.7; do
	curl -sSfL https://static.crates.io/crates/${crate%-*}/$crate.crate | tar -xz -C vendor
	VENDORED+=(--config "patch.crates-io.${crate%-*}.path='vendor/$crate'")
done
git apply --directory=vendor ../patches/dependencies.patch

# parking_lot's clock (the instant crate) imports _emscripten_get_now, a name Emscripten no longer has
echo 'double emscripten_get_now(void); double _emscripten_get_now(void) { return emscripten_get_now(); }' | emcc -xc -c - -o get_now.o

# Emscripten's Rust standard library only comes with unwinding panics, and yacrd asks for aborting ones.
# --cap-lints: sled turns lints into errors, and today's Rust has new ones. Not --locked: the two crates now come from the copies
export RUSTFLAGS="--cap-lints=warn $(EM_RUST_FLAGS -sDEFAULT_TO_CXX $PWD/get_now.o)"
cargo build "${VENDORED[@]}" --config 'profile.release.panic="unwind"' --release --target wasm32-unknown-emscripten -j4
cp target/wasm32-unknown-emscripten/release/yacrd.{js,wasm} ../build/
