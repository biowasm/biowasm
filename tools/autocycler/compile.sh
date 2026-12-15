#!/bin/bash

set -e

EM_RUST

# Emscripten says stdout is a terminal, so Autocycler would colour its log with escape codes
echo 'Module.preRun = () => { ENV.NO_COLOR = "1" };' > no_color.js

# 4GB because the usual input, 24 assemblies of a 5Mbp genome, runs out of memory with the default 2GB.
# Not --locked: the patch takes ctrlc out of Cargo.lock. Autocycler asks for Rust 1.93 but 1.91 builds it
export RUSTFLAGS=$(EM_RUST_FLAGS -sDEFAULT_TO_CXX -sMAXIMUM_MEMORY=4GB --pre-js=$PWD/no_color.js)
cargo build --release --ignore-rust-version --target wasm32-unknown-emscripten -j4
cp target/wasm32-unknown-emscripten/release/autocycler.{js,wasm} ../build/
