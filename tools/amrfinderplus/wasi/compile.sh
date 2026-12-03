#!/bin/bash
set -e

# amrfinder runs these programs through system(), which WASI doesn't have, so only they are built
VERSION=$(cat version.txt)
for program in amr_report dna_mutation fasta_check fasta_extract fasta2parts gff_check; do
	objs=$(grep "^${program}OBJS=" Makefile | cut -d= -f2)
	$CXX -O2 -std=gnu++20 -DNDEBUG -DSVN_REV=\"$VERSION\" -include wasi-extras.h $WASI_CFLAGS $WASI_EXCEPTIONS_CFLAGS \
		${objs//.o/.cpp} \
		-o ../wasi/build/$program.wasm $WASI_LDFLAGS $WASI_EXCEPTIONS_LDFLAGS
done
