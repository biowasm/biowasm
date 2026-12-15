#!/bin/bash

set -e

# rust-htslib runs bindgen over htslib's headers, which needs libclang
[[ -d /usr/lib/llvm-20 ]] || {
	sudo apt-get update
	sudo apt-get install -y libclang-20-dev
}
EM_RUST
embuilder build zlib

# rust-htslib needs a few 32-bit casts: unpack the crate, patch it, and build against the copy
mkdir vendor
curl -sSfL https://static.crates.io/crates/rust-htslib/rust-htslib-0.46.0.crate | tar -xz -C vendor
git apply --directory=vendor ../patches/dependencies.patch

SYSROOT=$(em-config CACHE)/sysroot
export LIBCLANG_PATH=${LIBCLANG_PATH:-/usr/lib/llvm-20/lib}
export BINDGEN_EXTRA_CLANG_ARGS_wasm32_unknown_emscripten="--sysroot=$SYSROOT -fvisibility=default"
# Rust panics compile to Emscripten exceptions, so the catching they need cannot be disabled
export RUSTFLAGS=$(EM_RUST_FLAGS -O2 -s DISABLE_EXCEPTION_CATCHING=0)

# rust-htslib's ready-made bindings are for 64-bit Linux, so bindgen makes them. Not --locked: bindgen is not in Cargo.lock
cargo build --release --target wasm32-unknown-emscripten -j4 --features rust-htslib/bindgen \
	--config "patch.crates-io.rust-htslib.path='vendor/rust-htslib-0.46.0'" \
	--config "target.wasm32-unknown-emscripten.z.rustc-link-lib=['z']" \
	--config "target.wasm32-unknown-emscripten.z.include='$SYSROOT/include'" \
	--config "target.wasm32-unknown-emscripten.z.root='$SYSROOT'"
cp target/wasm32-unknown-emscripten/release/vcfbub.{js,wasm} ../build/
