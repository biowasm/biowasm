#!/bin/bash
set -e

# Same patch as the browser build: neither has threads or the network
git apply ../patches/$BRANCH.patch

# rust-htslib runs bindgen over htslib's headers, which needs libclang
[[ -d /usr/lib/llvm-20 ]] || {
	apt-get update
	apt-get install -y libclang-20-dev
}
WASI_RUST

# A few probability distributions come from the GNU Scientific Library
curl -sSfL https://ftp.gnu.org/gnu/gsl/gsl-2.8.tar.gz | tar -xz
(cd gsl-2.8 && ./configure --host=none-none-none --disable-shared CFLAGS="-O2 $WASI_CFLAGS" && make -j4)

# A few dependencies need small changes too: unpack those crates, patch them, and build against the copies
mkdir vendor
VENDORED=()
for crate in half-2.7.1 rust-htslib-1.0.2 sysinfo-0.15.9; do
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
# A build script (psm) compiles C for the build machine, which wasi-sdk's compiler cannot do
unset CC CXX AR RANLIB
export RUSTFLAGS="-Clink-self-contained=no $(printf -- '-Clink-arg=%s ' $WASI_LDFLAGS) -L$PWD/gsl-2.8/.libs -L$PWD/gsl-2.8/cblas/.libs"

# Not --locked: upstream does not ship a Cargo.lock.
# zlib and liblzma come from the wasi-sdk sysroot: the copies their crates bundle do not build for WASI
cargo build "${VENDORED[@]}" --release --target wasm32-wasip1 -j4 \
	--config "target.wasm32-wasip1.z.rustc-link-lib=['z']" \
	--config "target.wasm32-wasip1.z.include='$SYSROOT/include/wasm32-wasip1'" \
	--config "target.wasm32-wasip1.z.root='$SYSROOT'" \
	--config "target.wasm32-wasip1.lzma.rustc-link-lib=['lzma']"
cp target/wasm32-wasip1/release/varlociraptor.wasm ../wasi/build/
