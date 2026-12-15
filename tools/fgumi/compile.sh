#!/bin/bash

set -e

# rust-toolchain.toml pins the Rust version: rustup installs it and adds the target to it
EM_RUST

# Two dependencies need small changes too: unpack those crates, patch them, and build against the copies
mkdir vendor
VENDORED=()
for crate in rayon-core-1.13.0 voracious_radix_sort-1.2.0; do
	curl -sSfL https://static.crates.io/crates/${crate%-*}/$crate.crate | tar -xz -C vendor
	VENDORED+=(--config "patch.crates-io.${crate%-*}.path='vendor/$crate'")
done
git apply --directory=vendor ../patches/dependencies.patch

# folded_multiply: ahash hashes read names as on 64-bit machines, so a sort orders equal reads as the native build does.
# cap-lints: voracious_radix_sort compares lengths with 5 billion, an error on 32-bit now that it is a local copy
export RUSTFLAGS="$(EM_RUST_FLAGS -sDEFAULT_TO_CXX) --cfg folded_multiply --cap-lints=warn"
# Not --locked: Cargo.lock has to point at the copies
cargo build "${VENDORED[@]}" --release --target wasm32-unknown-emscripten -j4
cp target/wasm32-unknown-emscripten/release/fgumi.{js,wasm} ../build/
