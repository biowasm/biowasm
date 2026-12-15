#!/bin/bash

set -e

# rust-htslib runs bindgen over htslib's headers, which needs libclang
[[ -d /usr/lib/llvm-20 ]] || {
	sudo apt-get update
	sudo apt-get install -y libclang-20-dev
}
EM_RUST
embuilder build zlib

# A few probability distributions come from the GNU Scientific Library
curl -sSfL https://ftp.gnu.org/gnu/gsl/gsl-2.8.tar.gz | tar -xz
(cd gsl-2.8 && emconfigure ./configure --host=none-none-none --disable-shared CFLAGS=-O2 && emmake make -j4)

# A few dependencies need small changes too: unpack those crates, patch them, and build against the copies
mkdir vendor
VENDORED=()
for crate in half-2.7.1 rust-htslib-1.0.2 sysinfo-0.15.9; do
	curl -sSfL https://static.crates.io/crates/${crate%-*}/$crate.crate | tar -xz -C vendor
	VENDORED+=(--config "patch.crates-io.${crate%-*}.path='vendor/$crate'")
done
git apply --directory=vendor ../patches/dependencies.patch

SYSROOT=$(em-config CACHE)/sysroot
export LIBCLANG_PATH=${LIBCLANG_PATH:-/usr/lib/llvm-20/lib}
export BINDGEN_EXTRA_CLANG_ARGS_wasm32_unknown_emscripten="--sysroot=$SYSROOT -fvisibility=default"
# Rust panics compile to Emscripten exceptions, so the catching they need cannot be disabled
export RUSTFLAGS="$(EM_RUST_FLAGS -O2 -s DISABLE_EXCEPTION_CATCHING=0) -L$PWD/gsl-2.8/.libs -L$PWD/gsl-2.8/cblas/.libs"

# Not --locked: upstream does not ship a Cargo.lock
cargo build "${VENDORED[@]}" --release --target wasm32-unknown-emscripten -j4 \
	--config "target.wasm32-unknown-emscripten.z.rustc-link-lib=['z']" \
	--config "target.wasm32-unknown-emscripten.z.include='$SYSROOT/include'" \
	--config "target.wasm32-unknown-emscripten.z.root='$SYSROOT'"
cp target/wasm32-unknown-emscripten/release/varlociraptor.{js,wasm} ../build/
