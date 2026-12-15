#!/bin/bash
set -e

# Same patch as the browser build: neither has threads
git apply ../patches/$BRANCH.patch

WASI_RUST

# minimap2 (behind --contam) needs small changes: unpack its two crates, patch them, and build against the copies
mkdir vendor
VENDORED=()
for crate in minimap2-0.1.31+minimap2.2.30 minimap2-sys-0.1.30+minimap2.2.30; do
	curl -sSfL https://static.crates.io/crates/${crate%-*}/$crate.crate | tar -xz -C vendor
	VENDORED+=(--config "patch.crates-io.${crate%-*}.path='vendor/$crate'")
done
git apply --directory=vendor ../patches/dependencies.patch

# minimap2's C code is compiled and linked with wasi-sdk, like the minimap2 tool: its SSE calls become WebAssembly SIMD
export CC_wasm32_wasip1=$CC AR_wasm32_wasip1=$AR CFLAGS_wasm32_wasip1="$WASI_SIMD_CFLAGS $WASI_CFLAGS"
export CARGO_TARGET_WASM32_WASIP1_LINKER=$CC
export RUSTFLAGS="-Clink-self-contained=no $(printf -- '-Clink-arg=%s ' $WASI_LDFLAGS)"
# zlib and xz come from the wasi-sdk sysroot. Not --locked: Cargo.lock has to point the two crates at the copies
cargo build "${VENDORED[@]}" --release --target wasm32-wasip1 -j4 \
	--config "target.wasm32-wasip1.z.rustc-link-lib=['z']" \
	--config "target.wasm32-wasip1.lzma.rustc-link-lib=['lzma']"
cp target/wasm32-wasip1/release/chopper.wasm ../wasi/build/
