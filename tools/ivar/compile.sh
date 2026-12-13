#!/bin/bash

# Configure
./autogen.sh
emconfigure ./configure \
    CPPFLAGS="-I$(pwd)/../../htslib/src -s USE_ZLIB=1 -s USE_BZIP2=1"

# Need `-s ERROR_ON_UNDEFINED_SYMBOLS=0` to avoid error `undefined symbol: BZ2_bzBuffToBuffCompress (referenced by top-level compiled C/C++ code)`
emmake make \
    EXEEXT=.js \
    CXXFLAGS="-O2 -std=c++11" \
    LDFLAGS="$EM_FLAGS -L$(pwd)/../../htslib/src -s ERROR_ON_UNDEFINED_SYMBOLS=0 -Wno-error=js-compiler -O2 $LDFLAGS_LZMA"

mv src/ivar.{js,wasm} ../build/
