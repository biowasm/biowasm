#!/bin/bash

# Newer compilers reject a move constructor that is noexcept only where it is defined
sed -i 's/GList(GList<OBJ>&& other) noexcept:/GList(GList<OBJ>\&\& other):/' ../gclib/GList.hh

# WASI has no umask, and wasi-sdk's headers don't declare mkdtemp
make release LINKER=$CXX LDFLAGS="$WASI_LDFLAGS" \
	CXX="$CXX $WASI_CFLAGS -D'umask(mask)=0' -D'mkdtemp(template)=NULL'"
cp gffread ../wasi/build/gffread.wasm
