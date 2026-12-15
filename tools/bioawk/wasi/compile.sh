#!/bin/bash

sudo apt-get install -y bison

# maketab runs during the build, so it is compiled for this machine
bison -y -d awkgram.y
mv y.tab.c ytab.c
mv y.tab.h ytab.h
gcc maketab.c -o maketab
./maketab > proctab.c

$CC ytab.c b.c main.c parse.c proctab.c tran.c lib.c run.c lex.c addon.c -o ../wasi/build/bioawk.wasm -O2 $WASI_CFLAGS -mllvm -wasm-enable-sjlj -mllvm -wasm-use-legacy-eh=false $WASI_LDFLAGS -lsetjmp -lz -lm
