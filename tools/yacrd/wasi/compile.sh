#!/bin/bash
set -e

# Same patch as the browser build: neither has threads
git apply ../patches/$BRANCH.patch

WASI_RUST

# Two dependencies need small changes: unpack those crates, patch them, and build against the copies.
# rustc-hash hashes by pointer width, which changes the order of the reads in the report; sled calls what WASI lacks
mkdir vendor
VENDORED=()
for crate in rustc-hash-1.1.0 sled-0.34.7; do
	curl -sSfL https://static.crates.io/crates/${crate%-*}/$crate.crate | tar -xz -C vendor
	VENDORED+=(--config "patch.crates-io.${crate%-*}.path='vendor/$crate'")
done
git apply --directory=vendor ../patches/dependencies.patch

# Link with wasi-sdk, like the C tools, and take bzip2 and xz from its sysroot instead of compiling the crates' copies.
# --cap-lints: sled turns lints into errors, and today's Rust has new ones. Not --locked: the two crates now come from the copies
export CARGO_TARGET_WASM32_WASIP1_LINKER=$CC
export RUSTFLAGS="--cap-lints=warn -Clink-self-contained=no $(printf -- '-Clink-arg=%s ' $WASI_LDFLAGS)"
cargo build "${VENDORED[@]}" --release --target wasm32-wasip1 -j4 \
	--config "target.wasm32-wasip1.bzip2.rustc-link-lib=['bz2']" \
	--config "target.wasm32-wasip1.lzma.rustc-link-lib=['lzma']"
cp target/wasm32-wasip1/release/yacrd.wasm ../wasi/build/
