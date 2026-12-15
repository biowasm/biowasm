#!/bin/bash

set -e

EM_RUST

# Three dependencies need small changes: unpack those crates, patch them, and build against the copies
mkdir vendor
VENDORED=()
for crate in gfa-0.10.1 rustc-hash-2.1.4 succinct-0.5.2; do
	curl -sSfL https://static.crates.io/crates/${crate%-*}/$crate.crate | tar -xz -C vendor
	VENDORED+=(--config "patch.crates-io.${crate%-*}.path='vendor/$crate'")
done
git apply --directory=vendor ../patches/dependencies.patch

export RUSTFLAGS=$(EM_RUST_FLAGS -sDEFAULT_TO_CXX)
# Not --locked: upstream has no Cargo.lock. Its release profile asks for debug info, which would go into the .wasm
cargo build "${VENDORED[@]}" --config 'profile.release.debug=false' --release --target wasm32-unknown-emscripten -j4
cp target/wasm32-unknown-emscripten/release/gfaffix.{js,wasm} ../build/
