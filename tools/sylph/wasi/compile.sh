#!/bin/bash
set -e

# Same patch as the browser build: both run everything on one thread
git apply ../patches/$BRANCH.patch

WASI_RUST

# Four dependencies need small changes: unpack those crates, patch them, and build against the copies
cargo fetch --locked --target wasm32-wasip1
mkdir vendor
VENDORED=()
for crate in needletail-0.5.1 rand-0.8.7 rayon-core-1.13.0 simple_logger-3.0.0; do
	tar -xzf ~/.cargo/registry/cache/*/$crate.crate -C vendor
	VENDORED+=(--config "patch.crates-io.${crate%-*}.path='vendor/$crate'")
done
git apply --directory=vendor ../patches/dependencies.patch

# Link with wasi-sdk, like the C tools, and take bzip2 and xz from its sysroot instead of compiling the crates' copies
export CARGO_TARGET_WASM32_WASIP1_LINKER=$CC
export RUSTFLAGS="-Clink-self-contained=no $(printf -- '-Clink-arg=%s ' $WASI_LDFLAGS)"
# Not --locked: the patched crates are no longer the ones in Cargo.lock
cargo build "${VENDORED[@]}" --release --target wasm32-wasip1 -j4 \
	--config "target.wasm32-wasip1.bzip2.rustc-link-lib=['bz2']" \
	--config "target.wasm32-wasip1.lzma.rustc-link-lib=['lzma']"
cp target/wasm32-wasip1/release/sylph.wasm ../wasi/build/
