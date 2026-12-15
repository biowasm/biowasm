#!/bin/bash

set -e

EM_RUST

# Two dependencies need a one-line change: unpack those crates, patch them, and build against the copies
cargo fetch --locked --target wasm32-unknown-emscripten
mkdir vendor
VENDORED=()
for crate in needletail-0.5.1 thread-id-3.3.0; do
	tar -xzf ~/.cargo/registry/cache/*/$crate.crate -C vendor
	VENDORED+=(--config "patch.crates-io.${crate%-*}.path='vendor/$crate'")
done
git apply --directory=vendor ../patches/dependencies.patch

# fastrand's clock (the instant crate) imports _emscripten_get_now, a name Emscripten no longer has
echo 'double emscripten_get_now(void); double _emscripten_get_now(void) { return emscripten_get_now(); }' | emcc -xc -c - -o get_now.o

# Emscripten's Rust standard library only comes with unwinding panics, and skani asks for aborting ones
export RUSTFLAGS=$(EM_RUST_FLAGS -sDEFAULT_TO_CXX $PWD/get_now.o)
cargo build "${VENDORED[@]}" --config 'profile.release.panic="unwind"' --release --target wasm32-unknown-emscripten -j4
cp target/wasm32-unknown-emscripten/release/skani.{js,wasm} ../build/
