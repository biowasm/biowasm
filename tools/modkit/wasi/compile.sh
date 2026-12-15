#!/bin/bash
set -e

# Same patch as the browser build: both run everything on one thread
git apply ../patches/$BRANCH.patch

# rust-htslib runs bindgen over htslib's headers, which needs libclang
command -v clang-20 > /dev/null || {
	apt-get update
	apt-get install -y libclang-20-dev
}
# Upstream pins Rust 1.90; build with the toolchain the other tools use
rm rust-toolchain.toml
WASI_RUST

# Same patched dependencies as the browser build
mkdir vendor
VENDORED=()
for crate in bigtools-0.5.8 crossbeam-channel-0.5.17 log4rs-1.4.0 rayon-core-1.13.0 rust-htslib-0.46.0 thread-id-5.1.0 tracing-appender-0.2.3; do
	curl -sSfL https://static.crates.io/crates/${crate%-*}/$crate.crate | tar -xz -C vendor
	VENDORED+=(--config "patch.crates-io.${crate%-*}.path='vendor/$crate'")
done
git apply --directory=vendor ../patches/dependencies.patch

SYSROOT=/opt/wasi-sdk/share/wasi-sysroot
export LIBCLANG_PATH=${LIBCLANG_PATH:-/usr/lib/llvm-20/lib}
export BINDGEN_EXTRA_CLANG_ARGS_wasm32_wasip1="--sysroot=$SYSROOT -fvisibility=default"
# htslib's C code is compiled and linked with wasi-sdk, like the C tools
export CC_wasm32_wasip1=$CC AR_wasm32_wasip1=$AR CFLAGS_wasm32_wasip1="$WASI_CFLAGS"
export CARGO_TARGET_WASM32_WASIP1_LINKER=$CC
# Some build scripts compile C for the build machine, which wasi-sdk's compiler cannot do
unset CC CXX AR RANLIB
export RUSTFLAGS="-Clink-self-contained=no $(printf -- '-Clink-arg=%s ' $WASI_LDFLAGS)"

# zlib and liblzma come from the wasi-sdk sysroot (the xz bundled with lzma-sys does not compile for WASI)
cargo build "${VENDORED[@]}" --release --target wasm32-wasip1 -p modkit -j4 \
	--config "target.wasm32-wasip1.z.rustc-link-lib=['z']" \
	--config "target.wasm32-wasip1.z.include='$SYSROOT/include/wasm32-wasip1'" \
	--config "target.wasm32-wasip1.z.root='$SYSROOT'" \
	--config "target.wasm32-wasip1.lzma.rustc-link-lib=['lzma']" \
	--config "target.wasm32-wasip1.lzma.include='$SYSROOT/include/wasm32-wasip1'"
cp target/wasm32-wasip1/release/modkit.wasm ../wasi/build/
