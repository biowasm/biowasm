#!/bin/bash

set -e

EM_RUST

# Three dependencies need small changes too: unpack those crates, patch them, and build against the copies
cargo fetch --locked --target wasm32-unknown-emscripten
REGISTRY=$(ls -d "${CARGO_HOME:-$HOME/.cargo}"/registry/cache/*/ | head -1)
mkdir vendor
VENDORED=()
for crate in fastqc-rust-1.1.1 rapidgzip-core-0.3.1 rayon-core-1.13.0; do
	tar -xzf "$REGISTRY/$crate.crate" -C vendor
	VENDORED+=(--config "patch.crates-io.${crate%-*}.path='vendor/$crate'")
done
git apply --directory=vendor ../patches/dependencies.patch

export RUSTFLAGS=$(EM_RUST_FLAGS -sDEFAULT_TO_CXX)
cargo build "${VENDORED[@]}" --release --target wasm32-unknown-emscripten -j4
cp target/wasm32-unknown-emscripten/release/trim_galore.{js,wasm} ../build/
