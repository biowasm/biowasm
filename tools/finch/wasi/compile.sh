#!/bin/bash
set -e

# Same patch as the browser build: both run on one thread and cannot mmap
git apply ../patches/$BRANCH.patch

WASI_RUST
# Not --locked: the patch takes memmap out of Cargo.lock
cargo build --release --target wasm32-wasip1 -p finch_cli --bin finch -j4
cp target/wasm32-wasip1/release/finch.wasm ../wasi/build/
