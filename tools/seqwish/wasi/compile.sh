#!/bin/bash
set -e

# Same patch as the browser build: both run on one thread and cannot mmap
git apply ../patches/$BRANCH.patch

WASI_RUST

# ragc (the .agc reader) also builds as a C library, which wasi-sdk cannot link: build against a copy patched to skip it
mkdir -p vendor/ragc
curl -sSfL https://github.com/AndreaGuarracino/ragc/archive/c2d7ac2f40b80bab7b17b3c038f755f061dd5593.tar.gz | tar -xz -C vendor/ragc --strip-components=1
git apply --directory=vendor ../patches/dependencies.patch

# Link with wasi-sdk, like the C tools: its wasi-extras has the mkdtemp and mkstemp that seqwish's temporary files need
export CARGO_TARGET_WASM32_WASIP1_LINKER=$CC
export RUSTFLAGS="-Clink-self-contained=no $(printf -- '-Clink-arg=%s ' $WASI_LDFLAGS)"
# Not --locked: the patches take sucds out of Cargo.lock and point ragc at the copy
cargo build --config "patch.'https://github.com/AndreaGuarracino/ragc'.ragc-core.path='vendor/ragc/ragc-core'" --release --target wasm32-wasip1 -j4
cp target/wasm32-wasip1/release/seqwish.wasm ../wasi/build/
