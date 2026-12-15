#!/bin/bash
set -e

# Same patches as the browser build: both run everything on one thread
git apply ../patches/$BRANCH.patch

WASI_RUST

cargo fetch --locked --target wasm32-wasip1
REGISTRY=$(ls -d "${CARGO_HOME:-$HOME/.cargo}"/registry/cache/*/ | head -1)
mkdir vendor
VENDORED=()
for crate in fastqc-rust-1.1.1 rapidgzip-core-0.3.1 rayon-core-1.13.0; do
	tar -xzf "$REGISTRY/$crate.crate" -C vendor
	VENDORED+=(--config "patch.crates-io.${crate%-*}.path='vendor/$crate'")
done
git apply --directory=vendor ../patches/dependencies.patch

# mimalloc's C code is compiled by wasi-sdk, through the CC that WASI_SDK exports
cargo build "${VENDORED[@]}" --release --target wasm32-wasip1 -j4
cp target/wasm32-wasip1/release/trim_galore.wasm ../wasi/build/
