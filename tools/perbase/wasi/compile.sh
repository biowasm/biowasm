#!/bin/bash
set -e

# Same patch as the browser build: both run everything on one thread
git apply ../patches/$BRANCH.patch

# rust-htslib runs bindgen over htslib's headers, which needs libclang
command -v clang-20 > /dev/null || {
	apt-get update
	apt-get install -y libclang-20-dev
}
WASI_RUST

SYSROOT=/opt/wasi-sdk/share/wasi-sysroot
export LIBCLANG_PATH=${LIBCLANG_PATH:-/usr/lib/llvm-20/lib}
export BINDGEN_EXTRA_CLANG_ARGS_wasm32_wasip1="--sysroot=$SYSROOT -fvisibility=default"
# htslib's C code is compiled and linked with wasi-sdk, like the C tools
export CC_wasm32_wasip1=$CC AR_wasm32_wasip1=$AR CFLAGS_wasm32_wasip1="$WASI_CFLAGS"
export CARGO_TARGET_WASM32_WASIP1_LINKER=$CC
export RUSTFLAGS="-Clink-self-contained=no $(printf -- '-Clink-arg=%s ' $WASI_LDFLAGS)"

cargo build --release --locked --target wasm32-wasip1 -j4 \
	--config "target.wasm32-wasip1.z.rustc-link-lib=['z']" \
	--config "target.wasm32-wasip1.z.include='$SYSROOT/include/wasm32-wasip1'" \
	--config "target.wasm32-wasip1.z.root='$SYSROOT'"
cp target/wasm32-wasip1/release/perbase.wasm ../wasi/build/
