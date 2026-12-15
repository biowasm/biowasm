#!/bin/bash
set -e

WASI_RUST

# bzip2-sys 0.1.8 only declares bzip2's functions on Unix and Windows; 0.1.11 has the same bzip2 and declares them everywhere
cargo update -p bzip2-sys --precise 0.1.11+1.0.8

# Link with wasi-sdk, like the C tools, and take bzip2 and xz from its sysroot instead of compiling the crates' copies
export CARGO_TARGET_WASM32_WASIP1_LINKER=$CC
export RUSTFLAGS="-Clink-self-contained=no $(printf -- '-Clink-arg=%s ' $WASI_LDFLAGS)"
cargo build --release --locked --target wasm32-wasip1 -j4 \
	--config "target.wasm32-wasip1.bzip2.rustc-link-lib=['bz2']" \
	--config "target.wasm32-wasip1.lzma.rustc-link-lib=['lzma']"
cp target/wasm32-wasip1/release/fpa.wasm ../wasi/build/
