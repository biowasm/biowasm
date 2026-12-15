#!/bin/bash
set -e

# Same patch as the browser build: neither has threads or a 64-bit usize
git apply ../patches/$BRANCH.patch

WASI_RUST

# needletail also builds as a C library, which wasi-sdk cannot link: build against a copy patched to skip it
mkdir vendor
curl -sSfL https://static.crates.io/crates/needletail/needletail-0.5.1.crate | tar -xz -C vendor
git apply --directory=vendor ../patches/dependencies.patch

# Link with wasi-sdk, like the C tools, and take xz from its sysroot: the copy in the lzma-sys crate does not build for WASI
export CARGO_TARGET_WASM32_WASIP1_LINKER=$CC
export RUSTFLAGS="-Clink-self-contained=no $(printf -- '-Clink-arg=%s ' $WASI_LDFLAGS)"
# Not --locked: Cargo.lock has to point needletail at the copy
cargo build --config "patch.crates-io.needletail.path='vendor/needletail-0.5.1'" --release --target wasm32-wasip1 -j4 \
	--config "target.wasm32-wasip1.lzma.rustc-link-lib=['lzma']"
cp target/wasm32-wasip1/release/rasusa.wasm ../wasi/build/
