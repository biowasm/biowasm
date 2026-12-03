#!/bin/bash

$CXX -O2 -std=c++11 $WASI_CFLAGS -I../../htslib/src \
	src/{ivar,call_consensus_pileup,alignment,suffix_tree,trim_primer_quality,remove_reads_from_amplicon,call_variants,primer_bed,allele_functions,get_masked_amplicons,get_common_variants,parse_gff,ref_seq,interval_tree}.cpp \
	../../htslib/src/libhts.a \
	-o ../wasi/build/ivar.wasm $WASI_LDFLAGS -lz -lbz2 -llzma
