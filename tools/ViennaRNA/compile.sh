#!/bin/bash
set -e

sudo apt-get update
sudo apt-get install -y automake libtool pkg-config gengetopt xxd

# The git repo has no configure script, and ships two libraries as archives
tar -xzf src/libsvm-3.37.tar.gz -C src
tar -xzf src/dlib-20.0.1.tar.gz -C src
autoreconf -i

emconfigure ./configure $EM_CONFIGURE_FLAGS CFLAGS=-O2 CXXFLAGS=-O2 --disable-shared --disable-lto --disable-openmp --disable-pthreads --disable-simd --disable-tty-colors --without-perl --without-python --without-kinfold --without-forester --without-kinwalker --without-rnalocmin --without-rnaxplorer --without-doc
emmake make -C src -j4 CCLD=em++

# Link each program again with biowasm's flags, its main() behind the one the patch adds
emcc -c src/bin/biowasm.c -o biowasm.o -O2 -Isrc
for program in RNAfold RNAcofold RNAalifold RNAplfold RNAsubopt RNAeval RNAduplex RNAup RNAinverse RNAplot RNAdistance RNALfold RNAplex RNAPKplex; do
	emcc -c src/bin/$program.c -o $program.o -O2 -Dmain=program_main -DHAVE_CONFIG_H -I. -Isrc
	em++ $program.o biowasm.o src/bin/${program}_cmdl.o src/bin/.libs/libhelpers.a src/ViennaRNA/.libs/libRNA_conv.a src/ViennaRNA/.libs/libRNA_special_const.a -o ../build/$program.js -O2 $EM_FLAGS
done
