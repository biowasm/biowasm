#!/bin/bash

set -e

# rust-htslib runs bindgen over htslib's headers, which needs libclang
[[ -d /usr/lib/llvm-20 ]] || {
	sudo apt-get update
	sudo apt-get install -y libclang-20-dev
}
EM_RUST
embuilder build zlib

# A few dependencies need small changes too: unpack those crates, patch them, and build against the copies
mkdir vendor
VENDORED=()
for crate in bird_tool_utils-0.5.2 finch-0.6.2 galah-0.5.2 needletail-0.5.1 rust-htslib-0.46.0; do
	curl -sSfL https://static.crates.io/crates/${crate%-*}/$crate.crate | tar -xz -C vendor
	VENDORED+=(--config "patch.crates-io.${crate%-*}.path='vendor/$crate'")
done
git apply --directory=vendor ../patches/dependencies.patch

SYSROOT=$(em-config CACHE)/sysroot
export LIBCLANG_PATH=${LIBCLANG_PATH:-/usr/lib/llvm-20/lib}
export BINDGEN_EXTRA_CLANG_ARGS_wasm32_unknown_emscripten="--sysroot=$SYSROOT -fvisibility=default"
# Rust panics compile to Emscripten exceptions, so the catching they need cannot be disabled
export RUSTFLAGS=$(EM_RUST_FLAGS -O2 -s DISABLE_EXCEPTION_CATCHING=0)

# rust-htslib's ready-made bindings are for 64-bit Linux, so bindgen makes them. Not --locked: bindgen is not in Cargo.lock
cargo build "${VENDORED[@]}" --release --target wasm32-unknown-emscripten -j4 --features rust-htslib/bindgen \
	--config "target.wasm32-unknown-emscripten.z.rustc-link-lib=['z']" \
	--config "target.wasm32-unknown-emscripten.z.include='$SYSROOT/include'" \
	--config "target.wasm32-unknown-emscripten.z.root='$SYSROOT'"
cp target/wasm32-unknown-emscripten/release/coverm.{js,wasm} ../build/
