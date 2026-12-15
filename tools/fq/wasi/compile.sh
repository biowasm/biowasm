#!/bin/bash
set -e

# Same patches as the browser build, hidden from git so `fq --version` doesn't say "dirty"
git apply ../patches/$BRANCH.patch
git update-index --assume-unchanged $(git ls-files -m)
mkdir target
curl -sSfL https://static.crates.io/crates/rand/rand-0.8.5.crate | tar -xz -C target
git apply --directory=target ../patches/dependencies.patch

WASI_RUST
cargo build --release --locked --target wasm32-wasip1 -j4 --config "patch.crates-io.rand.path='target/rand-0.8.5'"
cp target/wasm32-wasip1/release/fq.wasm ../wasi/build/
