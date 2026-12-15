#!/bin/bash
set -e

# rust-htslib runs bindgen over htslib's headers, which needs libclang
[[ -d /usr/lib/llvm-20 ]] || {
	apt-get update
	apt-get install -y libclang-20-dev
}
WASI_RUST

# rust-htslib needs a few 32-bit casts: unpack the crate, patch it, and build against the copy
mkdir vendor
curl -sSfL https://static.crates.io/crates/rust-htslib/rust-htslib-0.46.0.crate | tar -xz -C vendor
git apply --directory=vendor ../patches/dependencies.patch

SYSROOT=/opt/wasi-sdk/share/wasi-sysroot
export LIBCLANG_PATH=${LIBCLANG_PATH:-/usr/lib/llvm-20/lib}
export BINDGEN_EXTRA_CLANG_ARGS_wasm32_wasip1="--sysroot=$SYSROOT -fvisibility=default"
# htslib's C code is compiled and linked with wasi-sdk, like the C tools
export CC_wasm32_wasip1=$CC AR_wasm32_wasip1=$AR CFLAGS_wasm32_wasip1="$WASI_CFLAGS"
export CARGO_TARGET_WASM32_WASIP1_LINKER=$CC
export RUSTFLAGS="-Clink-self-contained=no $(printf -- '-Clink-arg=%s ' $WASI_LDFLAGS)"

# rust-htslib's ready-made bindings are for 64-bit Linux, so bindgen makes them. Not --locked: bindgen is not in Cargo.lock.
# zlib comes from the wasi-sdk sysroot: the copy its crate bundles does not build for WASI
cargo build --release --target wasm32-wasip1 -j4 --features rust-htslib/bindgen \
	--config "patch.crates-io.rust-htslib.path='vendor/rust-htslib-0.46.0'" \
	--config "target.wasm32-wasip1.z.rustc-link-lib=['z']" \
	--config "target.wasm32-wasip1.z.include='$SYSROOT/include/wasm32-wasip1'" \
	--config "target.wasm32-wasip1.z.root='$SYSROOT'"
cp target/wasm32-wasip1/release/vcfbub.wasm ../wasi/build/
