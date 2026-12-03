#!/bin/bash

if [[ "$BRANCH" == "v3.3.1" ]]; then
	# autogen.sh won't generate ./configure without libtoolize
	sudo apt-get install -y libtool

	./autogen.sh

	# Emscripten now ships libopenmp, so configure finds it and kalign aborts spawning threads
	emconfigure ./configure --without-openmp

	emmake make EXEEXT=".js" CFLAGS="-O3 -s ERROR_ON_UNDEFINED_SYMBOLS=0 $EM_FLAGS"
	cp src/kalign.* ../build/
else
	# kalign 4 builds with CMake
	emcmake cmake -B build-wasm -DBUILD_SHARED_LIBS=OFF -DBUILD_TESTING=OFF -DCMAKE_EXE_LINKER_FLAGS="${EM_FLAGS//-s /-s}" .
	emmake make -C build-wasm -j4 kalign-bin
	cp build-wasm/src/kalign.{js,wasm} ../build/
fi
