#!/bin/bash

set -e

EM_RUST

# A few dependencies need small changes too: unpack those crates, patch them, and build against the copies
cargo fetch --locked --target wasm32-unknown-emscripten
REGISTRY=$(ls -d "${CARGO_HOME:-$HOME/.cargo}"/registry/cache/*/ | head -1)
mkdir vendor
VENDORED=()
for crate in cf1-rs-0.6.2 epserde-0.13.2 libradicl-0.21.2 needletail-0.7.4 paraseq-0.6.3 piscem-rs-0.13.0 rapidgzip-core-0.3.2 rayon-core-1.13.0 sux-0.15.6 thread-broker-0.1.0; do
	tar -xzf "$REGISTRY/$crate.crate" -C vendor
	VENDORED+=(--config "patch.crates-io.${crate%-*}.path='vendor/$crate'")
done
git apply --directory=vendor ../patches/dependencies.patch

# nothread.rs (added by the patch) stands in for std::thread::scope; --extern lets every crate use it
rustc --edition 2021 --target wasm32-unknown-emscripten -O -Cpanic=unwind --crate-type rlib nothread.rs --out-dir target

# EM_FLAGS go to the final link only: in RUSTFLAGS they would also reach the dependencies
export RUSTFLAGS="-Clink-arg=-sDEFAULT_TO_CXX -L $PWD/target --extern nothread=$PWD/target/libnothread.rlib"
cargo rustc "${VENDORED[@]}" --config 'profile.release.panic="unwind"' --release --target wasm32-unknown-emscripten -p salmon-cli --bin salmon --features sysalloc -j4 -- \
	$(EM_RUST_FLAGS -sEXIT_RUNTIME=1 -Oz)
cp target/wasm32-unknown-emscripten/release/salmon.{js,wasm} ../build/
