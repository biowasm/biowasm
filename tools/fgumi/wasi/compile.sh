#!/bin/bash
set -e

# Same patch as the browser build: both run everything on one thread
git apply ../patches/$BRANCH.patch

# rust-toolchain.toml pins the Rust version: rustup installs it and adds the target to it
WASI_RUST

# Two dependencies need small changes too: unpack those crates, patch them, and build against the copies
mkdir vendor
VENDORED=()
for crate in rayon-core-1.13.0 voracious_radix_sort-1.2.0; do
	curl -sSfL https://static.crates.io/crates/${crate%-*}/$crate.crate | tar -xz -C vendor
	VENDORED+=(--config "patch.crates-io.${crate%-*}.path='vendor/$crate'")
done
git apply --directory=vendor ../patches/dependencies.patch

# mimalloc and libdeflate are C: wasi-sdk compiles and links them, like the C tools.
# The build script's C code (libgit2) runs here, so not with wasi-sdk's compiler
export CC_wasm32_wasip1=$CC AR_wasm32_wasip1=$AR CFLAGS_wasm32_wasip1="$WASI_CFLAGS"
export CARGO_TARGET_WASM32_WASIP1_LINKER=$CC
unset CC CXX AR RANLIB
# folded_multiply: ahash hashes read names as on 64-bit machines, so a sort orders equal reads as the native build does.
# cap-lints: voracious_radix_sort compares lengths with 5 billion, an error on 32-bit now that it is a local copy
export RUSTFLAGS="-Clink-self-contained=no $(printf -- '-Clink-arg=%s ' $WASI_LDFLAGS) --cfg folded_multiply --cap-lints=warn"
# Not --locked: Cargo.lock has to point at the copies
cargo build "${VENDORED[@]}" --release --target wasm32-wasip1 -j4
cp target/wasm32-wasip1/release/fgumi.wasm ../wasi/build/
