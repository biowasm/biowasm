#!/bin/bash
set -e

# Cap'n Proto 0.7.0: its schema compiler is built for this machine, its runtime library for WASI
curl -sSfL https://capnproto.org/capnproto-c++-0.7.0.tar.gz | tar -xz
cd capnproto-c++-0.7.0
./configure --disable-shared CC=gcc CXX=g++ > /dev/null
make -j4 capnp capnpc-c++
mkdir bin && cp capnp capnpc-c++ bin/
make clean > /dev/null
cd src
# The space set aside for an arena is too small on a 32-bit target
sed -i 's/void\* arenaSpace\[18 + sizeof(kj::MutexGuarded<void\*>) \/ sizeof(void\*)\]/void* arenaSpace[20 + sizeof(kj::MutexGuarded<void*>) \/ sizeof(void*)]/' capnp/message.h
# "|| true": the files that need threads or sockets don't compile for WASI, and Mash doesn't use them
for file in $(find kj capnp -maxdepth 1 -name '*.c++' ! -name '*test*' ! -name 'compiler*' ! -name 'main.c++'); do
	$CXX -O2 -std=c++14 $WASI_CFLAGS $WASI_EXCEPTIONS_CFLAGS -I. -c $file -o ${file%.c++}.o || true
done
$AR rcs libcapnp.a kj/*.o capnp/*.o
cd ../..

# Boost headers, for -DUSE_BOOST
curl -sSfL https://sourceforge.net/projects/boost/files/boost/1.73.0/boost_1_73_0.tar.gz/download | tar -xz boost_1_73_0/boost

( cd src/mash/capnp && PATH="$PWD/../../../capnproto-c++-0.7.0/bin:$PATH" capnp compile -I ../../../capnproto-c++-0.7.0/src -oc++ MinHash.capnp )

$CXX -O2 -std=c++14 -DUSE_BOOST $WASI_CFLAGS $WASI_EXCEPTIONS_CFLAGS -Isrc -Icapnproto-c++-0.7.0/src -Iboost_1_73_0 \
	src/mash/{mash,Command,CommandBounds,CommandContain,CommandDistance,CommandFind,CommandInfo,CommandList,CommandPaste,CommandScreen,CommandSketch,CommandTaxScreen,CommandTriangle}.cpp \
	src/mash/{hash,HashList,HashPriorityQueue,HashSet,MinHashHeap,MurmurHash3,Sketch,sketchParameterSetup}.cpp \
	src/mash/capnp/MinHash.capnp.c++ capnproto-c++-0.7.0/src/libcapnp.a \
	-o ../wasi/build/mash.wasm $WASI_LDFLAGS $WASI_EXCEPTIONS_LDFLAGS -lz
