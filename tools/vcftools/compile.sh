#!/bin/bash

cd src/cpp
emcc -c bgzf.c -O2 -s USE_ZLIB=1
em++ *.cpp bgzf.o -o ../../../build/vcftools.js -O2 -std=c++14 -DPACKAGE_VERSION="\"${BRANCH#v}\"" $EM_FLAGS
