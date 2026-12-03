#!/bin/bash

# The release has ./configure ready-made. It gets no LDFLAGS: with those, every function looks available
curl -sSfL https://github.com/libarchive/libarchive/releases/download/v3.7.2/libarchive-3.7.2.tar.gz | tar -xz
cd libarchive-3.7.2
./configure $WASI_CONFIGURE_FLAGS --disable-shared --enable-bsdunzip=static \
	--disable-bsdtar --disable-bsdcat --disable-bsdcpio --disable-xattr --disable-acl \
	--without-xml2 --without-nettle --without-lzo2 --without-cng --without-lz4 --without-expat --without-zstd --without-openssl \
	CFLAGS="-O2 $WASI_CFLAGS" ac_cv_func_fchdir=yes

# -k: carry on past the three files that need user names or a terminal, which unzipping doesn't use
make -k bsdunzip
$AR rcs libarchive.a libarchive/*.o libarchive_fe/*.o
$CC -o ../../wasi/build/bsdunzip.wasm unzip/*.o libarchive.a $WASI_LDFLAGS -lz -lbz2 -llzma
