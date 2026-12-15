#!/bin/bash
set -e

# Same patch as the browser build: both run everything on one thread, without network
git apply ../patches/$BRANCH.patch

# rust-toolchain.toml pins the Rust version: rustup installs it and adds the target to it
WASI_RUST

# The URL of the dataset server is read from .env at compile time; this is the one releases use
echo "DATA_FULL_DOMAIN=https://data.clades.nextstrain.org/v3" > .env

# The only C code (zstd, xz, bzip2) is in the build script, which runs here, so not with wasi-sdk's compiler
unset CC CXX AR RANLIB
# Not --locked: the patch removes reqwest, so its dependencies leave Cargo.lock
cargo build --release --target wasm32-wasip1 -p nextclade-cli --bin nextclade -j4
cp target/wasm32-wasip1/release/nextclade.wasm ../wasi/build/
