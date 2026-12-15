#!/bin/bash
set -e

# Same patch as the browser build: both run everything on one thread
git apply ../patches/$BRANCH.patch

WASI_RUST

# rustc-serialize only knows Unix and Windows paths: unpack the crate, patch it, and build against the copy
mkdir vendor
curl -sSfL https://static.crates.io/crates/rustc-serialize/rustc-serialize-0.3.25.crate | tar -xz -C vendor
git apply --directory=vendor ../patches/dependencies.patch

# Link with wasi-sdk, like the C tools. The only C code (psm, for a macro crate) runs on this machine, so not with wasi-sdk's compiler
export CARGO_TARGET_WASM32_WASIP1_LINKER=$CC
unset CC CXX AR RANLIB
export RUSTFLAGS="-Clink-self-contained=no $(printf -- '-Clink-arg=%s ' $WASI_LDFLAGS)"

# Not --locked: upstream has no Cargo.lock. zlib is the wasi-sdk sysroot's, instead of compiling zlib-ng
cargo build --release --target wasm32-wasip1 -j4 \
	--config "patch.crates-io.rustc-serialize.path='vendor/rustc-serialize-0.3.25'" \
	--config "target.wasm32-wasip1.z.rustc-link-lib=['z']"
cp target/wasm32-wasip1/release/panacus.wasm ../wasi/build/
