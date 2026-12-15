#!/bin/bash

set -e

EM_RUST
embuilder build zlib

# minimap2 (behind --contam) needs small changes: unpack its two crates, patch them, and build against the copies
mkdir vendor
VENDORED=()
for crate in minimap2-0.1.31+minimap2.2.30 minimap2-sys-0.1.30+minimap2.2.30; do
	curl -sSfL https://static.crates.io/crates/${crate%-*}/$crate.crate | tar -xz -C vendor
	VENDORED+=(--config "patch.crates-io.${crate%-*}.path='vendor/$crate'")
done
git apply --directory=vendor ../patches/dependencies.patch

# Non-SIMD: minimap2's SSE2 code goes through the SIMDe that minimap2-sys ships.
# Not --locked: Cargo.lock has to point the two crates at the copies
export CFLAGS_wasm32_unknown_emscripten="-D__SSE2__"
export RUSTFLAGS=$(EM_RUST_FLAGS -sDEFAULT_TO_CXX $EM_FLAGS_SIMD)
cargo build "${VENDORED[@]}" --release --target wasm32-unknown-emscripten -j4 --features minimap2/simde \
	--config "target.wasm32-unknown-emscripten.z.rustc-link-lib=['z']"
cp target/wasm32-unknown-emscripten/release/chopper.{js,wasm} ../build/

# SIMD: Emscripten's headers turn the SSE calls into WebAssembly SIMD
export CFLAGS_wasm32_unknown_emscripten="-msimd128 -msse4.1"
export RUSTFLAGS=$(EM_RUST_FLAGS -sDEFAULT_TO_CXX)
cargo build "${VENDORED[@]}" --release --target wasm32-unknown-emscripten -j4 \
	--config "target.wasm32-unknown-emscripten.z.rustc-link-lib=['z']"
cp target/wasm32-unknown-emscripten/release/chopper.wasm ../build/chopper-simd.wasm
sed 's/chopper\.wasm/chopper-simd.wasm/' target/wasm32-unknown-emscripten/release/chopper.js > ../build/chopper-simd.js
