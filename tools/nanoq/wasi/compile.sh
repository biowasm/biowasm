#!/bin/bash
set -e

# Same patch as the browser build: the number of bases does not fit in 32 bits
git apply ../patches/$BRANCH.patch

WASI_RUST

# needletail also builds as a C library, which does not link here either: build against the patched copy.
# Not --locked: Cargo.lock expects needletail from crates.io, not the copy
mkdir vendor
curl -sSfL https://static.crates.io/crates/needletail/needletail-0.4.1.crate | tar -xz -C vendor
git apply --directory=vendor ../patches/dependencies.patch

# Link with wasi-sdk, like the C tools, and take bzip2 and xz from its sysroot instead of compiling the crates' copies
export CARGO_TARGET_WASM32_WASIP1_LINKER=$CC
export RUSTFLAGS="-Clink-self-contained=no $(printf -- '-Clink-arg=%s ' $WASI_LDFLAGS)"
cargo build --config "patch.crates-io.needletail.path='vendor/needletail-0.4.1'" --release --target wasm32-wasip1 -j4 \
	--config "target.wasm32-wasip1.bzip2.rustc-link-lib=['bz2']" \
	--config "target.wasm32-wasip1.lzma.rustc-link-lib=['lzma']"
cp target/wasm32-wasip1/release/nanoq.wasm ../wasi/build/
