#!/bin/bash
set -e

# Same patch as the browser build: neither has threads, named pipes or a 64-bit usize
git apply ../patches/$BRANCH.patch

# rust-htslib runs bindgen over htslib's headers, which needs libclang
[[ -d /usr/lib/llvm-20 ]] || {
	apt-get update
	apt-get install -y libclang-20-dev
}
WASI_RUST

# A few dependencies need small changes too: unpack those crates, patch them, and build against the copies
mkdir vendor
VENDORED=()
for crate in bird_tool_utils-0.5.2 finch-0.6.2 galah-0.5.2 needletail-0.5.1 rust-htslib-0.46.0; do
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
export RUSTFLAGS="-Clink-self-contained=no $(printf -- '-Clink-arg=%s ' $WASI_LDFLAGS)"

# rust-htslib's ready-made bindings are for 64-bit Linux, so bindgen makes them. Not --locked: bindgen is not in Cargo.lock.
# zlib and liblzma come from the wasi-sdk sysroot: the copies their crates bundle do not build for WASI
cargo build "${VENDORED[@]}" --release --target wasm32-wasip1 -j4 --features rust-htslib/bindgen \
	--config "target.wasm32-wasip1.z.rustc-link-lib=['z']" \
	--config "target.wasm32-wasip1.z.include='$SYSROOT/include/wasm32-wasip1'" \
	--config "target.wasm32-wasip1.z.root='$SYSROOT'" \
	--config "target.wasm32-wasip1.lzma.rustc-link-lib=['lzma']"
cp target/wasm32-wasip1/release/coverm.wasm ../wasi/build/
