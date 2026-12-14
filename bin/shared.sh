# Commonly used Emscripten compilation settings for WebAssembly modules that run in the browser.
# To load settings for development: . bin/shared.sh
EM_FLAGS=$(cat <<EOF
	-s USE_ZLIB=1
	-s INVOKE_RUN=0
	-s FORCE_FILESYSTEM=1
	-s EXPORTED_RUNTIME_METHODS=["callMain","FS","PROXYFS","WORKERFS"]
	-s MODULARIZE=1
	-s ENVIRONMENT=web,worker
	-s ALLOW_MEMORY_GROWTH=1
	-s STACK_SIZE=5MB
	-lworkerfs.js -lproxyfs.js
EOF
)
EM_FLAGS=$(echo $EM_FLAGS)  # Remove whitespace

# Add to the non-SIMD build of a tool that also ships a <program>-simd build; see bin/simd.js
EM_FLAGS_SIMD="--extern-post-js $(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/simd.js"

# Tools that are not built by Emscripten (e.g. Go) compile to WASI instead. Link an empty C program
# with these flags and bin/go-shim.js runs <program>.wasm on top of its filesystem; see EM_GO
EM_FLAGS_GO="-s SINGLE_FILE=1 --post-js $(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/go-shim.js"

# Clang 15/16 otherwise treats these warnings into errors (Emscripten appends EMCC_CFLAGS to every emcc call)
EMCC_CFLAGS=$(cat <<EOF
	-Wno-error=implicit-function-declaration
	-Wno-error=incompatible-function-pointer-types
	-Wno-error=int-conversion
	-Wno-error=unused-but-set-variable
	-Wno-error=unterminated-string-initialization
EOF
)
EMCC_CFLAGS=$(echo $EMCC_CFLAGS)  # Remove whitespace

# Fixes __DATE__ and __TIME__, so that two builds of the same version are byte-identical
SOURCE_DATE_EPOCH=1796083200  # Dec 1 2026

# Without this, autoconf guesses the build machine's triplet and configures for it instead
EM_CONFIGURE_FLAGS="--host=wasm32-unknown-emscripten"

# Emscripten ships libopenmp, so find_package(OpenMP) succeeds and pulls in the pthreads libc
EM_CMAKE_FLAGS="-DCMAKE_DISABLE_FIND_PACKAGE_OpenMP=ON -DOPENMP_FOUND=FALSE"

# Function to remove Nanosleep requirements for GNU tools (Nanosleep not supported in Emscripten)
function EM_GNU_NANOSLEEP() {
	echo "Running EM_GNU_NANOSLEEP..."
	sed -i 's|if ${gl_cv_func_sleep_works+:} false|if true|g' configure
	sed -i 's|if ${ac_cv_search_nanosleep+:} false|if true|g' configure
	sed -i 's|if ${gl_cv_func_nanosleep+:} false|if true|g' configure

	sed -i 's|if test ${gl_cv_func_sleep_works+y}|if true|g' configure
	sed -i 's|if test ${ac_cv_search_nanosleep+y}|if true|g' configure
	sed -i 's|if test ${gl_cv_func_nanosleep+y}|if true|g' configure
}

# Prevent ./configure from stalling at "checking whether strcasestr works in linear time..."
function EM_GNU_STRCASESTR_LINEAR() {
	echo "Running EM_GNU_STRCASESTR_LINEAR..."
	sed -i 's|if ${gl_cv_func_strcasestr_linear+:} false|if true|g' configure

	sed -i 's|if test ${gl_cv_func_strcasestr_linear+y}|if true|g' configure
}

# Rust tools: install the toolchain pinned here and the Emscripten target. Rust links through
# emcc, so EM_FLAGS still applies, but it has to reach the linker as -Clink-arg
function EM_RUST() {
	echo "Running EM_RUST..."
	command -v cargo > /dev/null || {
		curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal --default-toolchain "${RUST_VERSION:-1.91.0}"
		. "$HOME/.cargo/env"
	}
	rustup target add wasm32-unknown-emscripten
	export CC_wasm32_unknown_emscripten=emcc
	export AR_wasm32_unknown_emscripten=emar
	export CARGO_TARGET_WASM32_UNKNOWN_EMSCRIPTEN_LINKER=em++
}

# The EM_FLAGS a Rust build needs, as -Clink-arg for rustc. Extra args are appended
function EM_RUST_FLAGS() {
	printf -- "-Clink-arg=%s " $EM_FLAGS "$@"
}

# Go tools: install the toolchain pinned here. Go emits WebAssembly itself, so build with
# GOOS=wasip1 GOARCH=wasm into <program>.wasm, then create <program>.js using EM_FLAGS_GO.
# GOTOOLCHAIN=local fails a go.mod that needs a newer Go, instead of silently downloading one
function EM_GO() {
	echo "Running EM_GO..."
	local version=${GO_VERSION:-1.27.4}
	if [[ "$("$HOME/.go/bin/go" env GOVERSION 2>/dev/null)" != "go$version" ]]; then
		rm -rf "$HOME/.go" && mkdir -p "$HOME/.go"
		curl -sSfL "https://go.dev/dl/go$version.linux-$(dpkg --print-architecture).tar.gz" | tar -xz -C "$HOME/.go" --strip-components=1
	fi
	export PATH="$HOME/.go/bin:$PATH"
	export GOFLAGS=-buildvcs=false GOTOOLCHAIN=local
}

# Nim tools: install the toolchain pinned here. Nim compiles to C and -d:emscripten makes emcc
# its C compiler and linker, so build with $EM_NIM_FLAGS and give the linker $EM_FLAGS via --passL
function EM_NIM() {
	echo "Running EM_NIM..."
	local version=${NIM_VERSION:-2.4.2}
	if [[ "$("$HOME/.nim/bin/nim" --version 2>/dev/null | head -n1)" != *"Version $version "* ]]; then
		rm -rf "$HOME/.nim" && mkdir -p "$HOME/.nim"
		curl -sSfL "https://nim-lang.org/download/nim-$version-linux_$(dpkg --print-architecture | sed s/amd64/x64/).tar.xz" | tar -xJ -C "$HOME/.nim" --strip-components=1
	fi
	export PATH="$HOME/.nim/bin:$PATH"
	# nimble installs into the tool's own folder, and Nim looks there: with one folder for all,
	# a tool would build with whatever versions of its packages the tools before it left there
	export NIMBLE_DIR="$PWD/nimble"
}
# ORC because Nim's refc memory manager scans the C stack, which misses WebAssembly locals and
# frees live objects. main() comes from bin/nim-main.c, with nim_run.nim, because Nim's own can only run once
EM_NIM_FLAGS="--cpu:wasm32 --os:linux -d:emscripten --threads:off --mm:orc --noMain --passL:$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/nim-main.c --import:$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/nim_run.nim"

WASI_CONFIGURE_FLAGS="--host=wasm32-wasi"
WASI_CMAKE_FLAGS="-DCMAKE_TOOLCHAIN_FILE=/opt/wasi-sdk/share/cmake/wasi-sdk-p1.cmake"
# Emulate process IDs/CPU clocks/signals/mmap/ru_maxrss since not supported otherwise
WASI_CFLAGS="-D_WASI_EMULATED_GETPID -D_WASI_EMULATED_PROCESS_CLOCKS -D_WASI_EMULATED_SIGNAL -D_WASI_EMULATED_MMAN -Wno-error=implicit-function-declaration -Wno-error=int-conversion -Dru_maxrss=ru_utime.tv_sec*0"
WASI_LDFLAGS="-lwasi-emulated-getpid -lwasi-emulated-process-clocks -lwasi-emulated-signal -lwasi-emulated-mman -lwasi-extras -lc-printscan-long-double -Wl,--wrap=chmod -Wl,--unresolved-symbols=ignore-all -Wl,-z,stack-size=5242880 -Wl,--strip-debug"
# For tools written with x86 SSE calls: Emscripten's headers turn those into WebAssembly SIMD
WASI_SIMD_CFLAGS="-msimd128 -D__SSE__ -D__SSE2__ -D__SSE3__ -D__SSSE3__ -D__SSE4_1__ -isystem $EMSDK/upstream/emscripten/system/include/compat"
# For tools that use C++ exceptions. Their programs need a runtime with WebAssembly exception handling (wasmtime and Node have it)
WASI_EXCEPTIONS_CFLAGS="-fwasm-exceptions -mllvm -wasm-use-legacy-eh=false"
WASI_EXCEPTIONS_LDFLAGS="-fwasm-exceptions -lunwind"
# Rust tools: like EM_RUST, for Rust's WASI target
function WASI_RUST() {
	echo "Running WASI_RUST..."
	command -v cargo > /dev/null || {
		curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal --default-toolchain "${RUST_VERSION:-1.91.0}"
		. "$HOME/.cargo/env"
	}
	rustup target add wasm32-wasip1
}

# Nim tools: like EM_NIM_FLAGS, for wasi-sdk (EM_NIM installs Nim for both). Nim's own allocator
# expects page-aligned memory from mmap, which WASI only emulates, so it uses malloc instead.
# WASI has no CPU-time clock, so cpuTime() reads the monotonic one. It has no system calls or
# /dev/urandom either, so random bytes come from syscall() in wasi-extras.c
WASI_NIM_FLAGS="--cpu:wasm32 --os:linux --threads:off --mm:orc -d:useMalloc --cc:clang --clang.exe:wasm32-wasip1-clang --clang.linkerexe:wasm32-wasip1-clang --passC:-DCLOCK_THREAD_CPUTIME_ID=CLOCK_MONOTONIC --passC:-DSYS_getrandom=0 -u:nimNoGetRandom"

# Functions that wasi-sdk's libc lacks or that always fail there (mkstemp, popen, getuid, umask...)
WASI_EXTRAS="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/wasi-extras.c"
# Install wasi-sdk on first use, plus the libraries many tools need, so -lz, -lbz2, -llzma and -lsqlite3 just work
function WASI_SDK() {
	echo "Running WASI_SDK..."
	export PATH="/opt/wasi-sdk/bin:$PATH"
	export CC=wasm32-wasip1-clang CXX=wasm32-wasip1-clang++ AR=llvm-ar RANLIB=llvm-ranlib
	local sysroot=/opt/wasi-sdk/share/wasi-sysroot
	local dirs="--prefix=$sysroot --libdir=$sysroot/lib/wasm32-wasip1 --includedir=$sysroot/include/wasm32-wasip1"
	if [[ ! -e $sysroot/lib/wasm32-wasip1/libsqlite3.a ]]; then
		mkdir -p /opt/wasi-sdk
		curl -sSfL "https://github.com/WebAssembly/wasi-sdk/releases/download/wasi-sdk-34/wasi-sdk-34.0-$(uname -m | sed s/aarch64/arm64/)-linux.tar.gz" \
			| tar -xz -C /opt/wasi-sdk --strip-components=1

		(
			cd /tmp
			curl -sSfL https://github.com/madler/zlib/releases/download/v1.3.1/zlib-1.3.1.tar.gz | tar -xz
			cd zlib-1.3.1
			./configure --static $dirs
			make install
		)
		(
			cd /tmp
			curl -sSfL https://sourceware.org/pub/bzip2/bzip2-1.0.8.tar.gz | tar -xz
			cd bzip2-1.0.8
			make libbz2.a CC=$CC AR=$AR RANLIB=$RANLIB
			cp libbz2.a $sysroot/lib/wasm32-wasip1/
			cp bzlib.h $sysroot/include/wasm32-wasip1/
		)
		(
			cd /tmp
			curl -sSfL https://github.com/tukaani-project/xz/releases/download/v5.8.4/xz-5.8.4.tar.gz | tar -xz
			cd xz-5.8.4
			./configure $WASI_CONFIGURE_FLAGS $dirs --disable-shared --disable-threads --disable-nls --disable-doc --disable-scripts \
				--disable-xz --disable-xzdec --disable-lzmadec --disable-lzmainfo --disable-lzma-links
			make install
		)
		(
			cd /tmp
			curl -sSfL https://www.sqlite.org/2024/sqlite-autoconf-3460000.tar.gz | tar -xz
			cd sqlite-autoconf-3460000
			$CC -O2 $WASI_CFLAGS -DSQLITE_THREADSAFE=0 -DSQLITE_OMIT_LOAD_EXTENSION -c sqlite3.c
			$AR rcs $sysroot/lib/wasm32-wasip1/libsqlite3.a sqlite3.o
			cp sqlite3.h $sysroot/include/wasm32-wasip1/
		)
	fi

	# Rebuilt every time, so that a change to wasi-extras.c is picked up
	cp "${WASI_EXTRAS%.c}.h" $sysroot/include/wasm32-wasip1/
	$CC -O2 -c "$WASI_EXTRAS" -o /tmp/wasi-extras.o
	$AR rcs $sysroot/lib/wasm32-wasip1/libwasi-extras.a /tmp/wasi-extras.o
}

# Shared LZMA flags
LZMA_VERSION="5.2.5"
DIR_LZMA=../../htslib/src/xz-${LZMA_VERSION}/src/liblzma
CFLAGS_LZMA="-I${DIR_LZMA}/api -I${DIR_LZMA}/api/lzma"
LDFLAGS_LZMA="-L${DIR_LZMA}/.libs"

# Export vars and functions
export SOURCE_DATE_EPOCH EM_FLAGS EM_FLAGS_SIMD EM_FLAGS_GO EM_NIM_FLAGS EMCC_CFLAGS EM_CONFIGURE_FLAGS EM_CMAKE_FLAGS CFLAGS_LZMA LDFLAGS_LZMA WASI_CONFIGURE_FLAGS WASI_CMAKE_FLAGS WASI_CFLAGS WASI_LDFLAGS WASI_SIMD_CFLAGS WASI_EXCEPTIONS_CFLAGS WASI_EXCEPTIONS_LDFLAGS WASI_NIM_FLAGS WASI_EXTRAS;
export -f EM_GNU_NANOSLEEP EM_GNU_STRCASESTR_LINEAR EM_RUST EM_RUST_FLAGS EM_GO EM_NIM WASI_SDK WASI_RUST;
