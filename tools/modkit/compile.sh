#!/bin/bash

set -e

# rust-htslib runs bindgen over htslib's headers, which needs libclang
command -v clang-20 > /dev/null || {
	sudo apt-get update
	sudo apt-get install -y libclang-20-dev
}
# Upstream pins Rust 1.90; build with the toolchain the other tools use
rm rust-toolchain.toml
EM_RUST
embuilder build zlib

# A few dependencies need small changes too: download those crates, patch them, and build against the copies.
# tracing-appender is not patched, only held at 0.2.3: later versions do not compile for WASI
mkdir vendor
VENDORED=()
for crate in bigtools-0.5.8 crossbeam-channel-0.5.17 log4rs-1.4.0 rayon-core-1.13.0 rust-htslib-0.46.0 thread-id-5.1.0 tracing-appender-0.2.3; do
	curl -sSfL https://static.crates.io/crates/${crate%-*}/$crate.crate | tar -xz -C vendor
	VENDORED+=(--config "patch.crates-io.${crate%-*}.path='vendor/$crate'")
done
git apply --directory=vendor ../patches/dependencies.patch

SYSROOT=$(em-config CACHE)/sysroot
export LIBCLANG_PATH=${LIBCLANG_PATH:-/usr/lib/llvm-20/lib}
export BINDGEN_EXTRA_CLANG_ARGS_wasm32_unknown_emscripten="--sysroot=$SYSROOT -fvisibility=default"
# Rust panics compile to Emscripten exceptions, so the catching they need cannot be disabled
export RUSTFLAGS=$(EM_RUST_FLAGS -O2 -s DISABLE_EXCEPTION_CATCHING=0)

# No --locked: upstream does not ship a Cargo.lock
cargo build "${VENDORED[@]}" --release --target wasm32-unknown-emscripten -p modkit -j4 \
	--config "target.wasm32-unknown-emscripten.z.rustc-link-lib=['z']" \
	--config "target.wasm32-unknown-emscripten.z.include='$SYSROOT/include'" \
	--config "target.wasm32-unknown-emscripten.z.root='$SYSROOT'"
cp target/wasm32-unknown-emscripten/release/modkit.{js,wasm} ../build/
