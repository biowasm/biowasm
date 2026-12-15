#!/bin/bash
set -e

# Same patch as the browser build: both run everything on one thread
git apply ../patches/$BRANCH.patch

WASI_RUST

# Three dependencies need small changes: unpack those crates, patch them, and build against the copies
mkdir vendor
VENDORED=()
for crate in gfa-0.10.1 rustc-hash-2.1.4 succinct-0.5.2; do
	curl -sSfL https://static.crates.io/crates/${crate%-*}/$crate.crate | tar -xz -C vendor
	VENDORED+=(--config "patch.crates-io.${crate%-*}.path='vendor/$crate'")
done
git apply --directory=vendor ../patches/dependencies.patch

# Link with wasi-sdk, like the C tools, and take zlib from its sysroot
export CARGO_TARGET_WASM32_WASIP1_LINKER=$CC
export RUSTFLAGS="-Clink-self-contained=no $(printf -- '-Clink-arg=%s ' $WASI_LDFLAGS)"
# Not --locked: upstream has no Cargo.lock
cargo build "${VENDORED[@]}" --config 'profile.release.debug=false' --release --target wasm32-wasip1 -j4 \
	--config "target.wasm32-wasip1.z.rustc-link-lib=['z']"
cp target/wasm32-wasip1/release/gfaffix.wasm ../wasi/build/
