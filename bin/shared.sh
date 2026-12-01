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

# Shared LZMA flags
LZMA_VERSION="5.2.5"
DIR_LZMA=../../htslib/src/xz-${LZMA_VERSION}/src/liblzma
CFLAGS_LZMA="-I${DIR_LZMA}/api -I${DIR_LZMA}/api/lzma"
LDFLAGS_LZMA="-L${DIR_LZMA}/.libs"

# Export vars and functions
export EM_FLAGS EM_FLAGS_SIMD EM_FLAGS_GO EMCC_CFLAGS EM_CONFIGURE_FLAGS EM_CMAKE_FLAGS CFLAGS_LZMA LDFLAGS_LZMA;
export -f EM_GNU_NANOSLEEP EM_GNU_STRCASESTR_LINEAR EM_RUST EM_RUST_FLAGS EM_GO;
