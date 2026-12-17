#!/bin/bash
# The patch routes the socket stack out of the wasm build: reqwest and rustls are target-gated
# to non-wasm, io::http_client and io::proxy get wasm versions whose requests fail, and
# rustls-native-certs/webpki-root-certs are limited to non-wasm Unix. Every command that does
# not download anything — `nextclade run --input-dataset ...`, `nextclade read-annotation` —
# works unchanged; `nextclade dataset get/list` and `nextclade sort` without a local index
# report that networking is unavailable.
set -e

EM_RUST

# getenv!() expands these at compile time
[ -f .env ] || cp .env.example .env

export RUSTFLAGS="$(EM_RUST_FLAGS -sMAXIMUM_MEMORY=4GB)"

cargo build --release --locked --target wasm32-unknown-emscripten -p nextclade-cli
cp target/wasm32-unknown-emscripten/release/nextclade.{js,wasm} ../build/
