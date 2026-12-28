#!/bin/bash
# Test WASI binaries (same idea as web/tests/test_cdn.cy.js)
# Usage: bin/test_wasi.sh [stg|prd]. Without an environment, tests the local builds in tools/*/wasi/build
set -uo pipefail
cd "$(dirname "$0")/.."

ENV=${1:-local}
DIR=$(mktemp -d)
mkdir $DIR/bin $DIR/wasm
TESTED=""
FAILED=0

# List the CDN files that the examples need, e.g. samtools/1.21/samtools.wasi.wasm
function cdn_files() {
	python3 -c '
import json, os
for tool in json.load(open("biowasm.json"))["tools"]:
	name = tool["name"]
	for version in tool["versions"]:
		if os.path.exists("tools/%s/wasi/examples/%s.sh" % (name, version["branch"])):
			for program in tool.get("programs", [name]):
				if not program.endswith("-simd"):
					print("%s/%s/%s.wasi.wasm" % (name, version["version"], program))
'
}

# Test the local builds, or the files on the CDN
WASM="$PWD/tools/*/wasi/build/*.wasm"
if [[ $ENV != local ]]; then
	[[ $ENV == prd ]] && CDN=https://biowasm.com/cdn/v3 || CDN=https://stg.biowasm.com/cdn/v3
	for file in $(cdn_files); do
		curl -sf -o $DIR/wasm/$(basename $file .wasi.wasm).wasm $CDN/$file || { FAILED=1; echo "FAIL $CDN/$file is missing"; }
	done
	WASM="$DIR/wasm/*.wasm"
fi

# Create script for each tool (need HOME=/ for Go tools like SeqKit)
for wasm in $WASM; do
	program=$DIR/bin/$(basename $wasm .wasm)
	printf '#!/bin/sh\nexec wasmtime run --dir .::/ --dir /tmp::/tmp --env HOME=/ %s "$@"\n' $wasm > $program
	chmod +x $program
done

# expect <example> <string>...: run the example in an empty folder and look for each string in its output
function expect() {
	local example=$1 output result=ok
	shift
	TESTED="$TESTED $example"

	mkdir $DIR/run
	output=$(cd $DIR/run && PATH=$DIR/bin:$PATH sh -e $OLDPWD/$example 2>&1)
	rm -rf $DIR/run

	for string in "$@"; do
		if [[ "$output" != *"$string"* ]]; then
			result=FAIL
			echo "$example: expected \"$string\""
		fi
	done
	[[ $result == FAIL ]] && FAILED=1 && echo "$output"
	echo "$result $example"
}

# ------------------------------------------------------------------------------
# Expected outputs
# ------------------------------------------------------------------------------

expect tools/htslib/wasi/examples/1.25.sh \
	$'chr1\t300\t400\tB' \
	$'regions.bed.gz:\tBED BGZF-compressed genomic region data'

expect tools/samtools/wasi/examples/1.25.sh \
	$'x1\t0\tref2\t1\t30\t20M\t*\t0\t0\tAGGTTTTATAAAACAAATAA\t????????????????????' \
	$'x6\t0\tref2\t14\t30\t23M\t*\t0\t0\tTAATTAAGTCTACAGAGCAACTA\t???????????????????????' \
	"12 + 0 mapped (100.00% : N/A)" \
	"all        all            12  01cb6d77  121c317a  5ab9b77f  01cb6d77  49ca66fe"

expect tools/seqtk/wasi/examples/v1.4.sh \
	$'>r1\nTGCAACGT' \
	$'r2\t8\t2\t0\t3\t3'

expect tools/wgsim/wasi/examples/a12da3375ff3b51a5594d4b6fa35591173ecc229.sh \
	"@chr1_358_828_1:0:0_0:0:0_0/1" \
	"GTAGCTAGCTAGGCTCCGATCGATTAGCAC"

expect tools/fasttree/wasi/examples/v2.2.0.sh \
	"(c:0.000000005,d:0.138210825,(a:0.065619418,b:0.000000005)0.954:0.138210329);"

expect tools/gfatools/wasi/examples/30ea19b3d513e7bf77b2e8d9a185b88f17eb2a2b.sh \
	"Number of segments: 2" \
	"Total segment length: 8" \
	"GGCC"

expect tools/bcftools/wasi/examples/1.25.sh \
	$'chr1:200\tC\tT' \
	$'number of records:\t3'

expect tools/bwa/wasi/examples/v0.7.19.sh \
	$'read1\t0\tchr1\t31\t60\t100M' \
	$'read2\t16\tchr1\t201\t60\t100M'

expect tools/minibwa/wasi/examples/v0.7.sh \
	$'@PG\tID:minibwa\tPN:minibwa\tVN:0.7-r421\tCL:minibwa map ref reads.fq' \
	$'read1\t0\tchr1\t31\t60\t100M' \
	$'read2\t16\tchr1\t201\t60\t100M'

expect tools/minimap2/wasi/examples/v2.31.sh \
	$'read1\t0\tchr1\t31\t60\t100M' \
	$'read3\t0\tchr1\t381\t60\t100M'

expect tools/perbase/wasi/examples/v1.4.1.sh \
	$'chrT\t25\tA\t2\t1\t0\t0\t0\t0\t1' \
	$'chrT\t21\t27\t3'

expect tools/rammap/wasi/examples/v1.2.0.sh \
	$'pair1\t99\tchr1\t151\t60\t100M\t=\t401\t350' \
	$'transcript1\t0\tchr1\t101\t60\t150M200N150M200N150M'

expect tools/seqkit/wasi/examples/v2.14.0.sh \
	"seqs.fa  FASTA   DNA          2       10        4        5        6" \
	$'>a\nNNACGT'

expect tools/kentutils/wasi/examples/v437_base.sh \
	"itemCount: 48" \
	"mean: 3.325000" \
	$'chr5\t1411027\t1411047\thDATA34401R\t0\t.\t1411027\t1411047\t221,55,118\t1\t20\t0\tagggggataaagggaaaggt' \
	$'variableStep chrom=chr2 span=5\n11\t7\n201\t9.25'

expect tools/lastz/wasi/examples/1.04.52.sh \
	$'target\t100\t300\tquery\t-\t60\t260\t197/201\t98.0%\t18371' \
	$'target\t100\t300\tquery\t-\t1.890000e+02'

expect tools/seq-align/wasi/examples/dc419887c246e6da4f21847cbd6c48edab446e14.sh \
	"hit 0.0 score: 6" \
	$'AC---GT\nACCCCGT' \
	"TACGA [3,13]"

expect tools/ssw/wasi/examples/ad452ea8b3fff0d8abe085d2ccb20e866260721c.sh \
	$'read1\t0\tchr1\t1\t4\t32=\t*\t0\t0\tACGTACGTACGTACGTGGCCTTAAGGCCTTAA\t*\tAS:i:64\tNM:i:0\tZS:i:56'

expect tools/vcfanno/wasi/examples/v0.3.10.sh \
	$'chr1\t100\t.\tA\tG\t50.0\tPASS\tknown_id=rs1;known_ac=12;known_af_percent=12.5' \
	$'chr1\t250\t.\tT\tC\t50.0\tPASS\t.'

expect tools/csvtk/wasi/examples/v0.39.0.sh \
	$'tissue,reads:sum,reads:mean\nbrain,1800.00,900.00\nliver,1600.00,800.00' \
	"S4       brain    1000"

expect tools/gotree/wasi/examples/v0.5.2.sh \
	$'0\t3\t1\thuman\t0.02000000\t0.37000000' \
	"+--------------- chicken"

expect tools/goalign/wasi/examples/v0.4.1.sh \
	$'>mouse\n..................T..' \
	$'>chicken\nMALWIRS'

expect tools/goleft/wasi/examples/v0.2.6.sh \
	$'unknown\tsample_issue_27_0001\t-9\t-9\t-9\t-9\t312\t304\t6\t1\t0.000\t312.00\t6517502\t0' \
	"out/out-indexcov-depth-18.png"

expect tools/bhtsne/wasi/examples/1a62a5d3842944d832837b5522143cf892908f53.sh \
	$'low1\t88.7448\t-78.4374' \
	$'high6\t-223.298\t-18.8659'

expect tools/hmmer/wasi/examples/hmmer-3.4.sh \
	"2.3e-67  214.0   3.0    2.6e-67  213.9   3.0    1.0  1  MYG_ESCGI" \
	"MYG_ESCGI 100 PIKYLEFISDAIIHVLHSRHPGDFGADAQAAMNKALELFRKDIAAKYK 147" \
	"#=GR MYG_ESCGI PP" \
	"1e-101  325.2   5.5   1.2e-101  325.1   5.5    1.0  1  MYG_ESCGI"

expect tools/infernal/wasi/examples/infernal-1.1.5.sh \
	"1 tRNA5                       5     3.73     74    72   21    2 0.783 0.489" \
	"mrum-tRNA.1         GGAGCUAUAGCUCAAU.GGC.AGAGCGUUUGGCUGACAU" \
	$'>tRNA5-sample1\nGUCCACAUGGUCCAGUUGGAGUACUUAUCCUUGGAGAGGAUGAGAUGCCGGGUUCGAUUC' \
	"tRNA5                   -1.65    0.66    3.91    5.63    2.516  30.931   0.715   1.086      507     368    1535    1281" \
	"(1) !   3.6e-32   71.4   0.0  mrum-tRNA.1      1     72 +  cm    no 0.50  -" \
	"(1) !     1e-32   71.4   0.0  tRNA5          1     72 +  cm    no 0.50  -" \
	"INFERNAL-1 [converted from 1.1.5]"

expect tools/ivar/wasi/examples/v1.4.4.sh \
	$'amplicon1_RIGHT\t4' \
	"Trimmed primers from 100% (7) of reads." \
	$'ref\t40\tT\tC\t0\t0\t0\t3\t0\t40\t0.75\t4\t0.05\tFALSE' \
	$'>Consensus_consensus_threshold_0_quality_20\nGTGCTG'

expect tools/jq/wasi/examples/jq-1.7.sh \
	$'BRCA1\nTP53' \
	$'17\t100338' \
	'["BRCA1","CFTR"]'

expect tools/jq/wasi/examples/jq-1.8.2.sh \
	$'BRCA1\nTP53' \
	$'17\t100338' \
	'["BRCA1","CFTR"]' \
	'{"total":289041,"others":["TP53","CFTR"]}'

expect tools/kalign/wasi/examples/v4.0.0.sh \
	$'>1aab_\n---GKGDPKKPRGKMSSYAFFVQTSREEHKKKHPDASVNFSEFSKKCSERWKTMSAKEKG\nKFEDMAKADKARYEREMKTYIPPKGE----------' \
	$'>2lef_A\n------M--HIKKPLNAFMLYMKEMRANVVAESTLKES--AAINQILGRRWHALSREEQA\nKYYELARKERQLHMQLYPGWSARDNYGKKKKRKREK' \
	$'>1aab_\n------GKGDPKKPRGKMSSYAFFVQTSREEHKKKHPDASVNFSEFSKKCSERWKTMSAK\nEKGKFEDMAKADKARYEREMKTYIPPKG----E------'

expect tools/libarchive/wasi/examples/v3.7.2.sh \
	"      128  01-01-26 11:00   notes/seqs.fa" \
	" extracting: notes/readme.txt" \
	"Two sequences for testing." \
	$'>seq2\nTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTGGGGGGGGGGGGGGGGGGGGGGGGGGGG'

expect tools/modbam2bed/wasi/examples/v0.10.0.sh \
	$'ecoli1\t2576\t2577\t5mC\t500\t+\t2576\t2577\t0,0,0\t2\t100.00\t0\t1\t0\t0\t0' \
	$'ecoli1\t2606\t2607\t5mC\t1000\t+\t2606\t2607\t0,0,0\t2\t50.00\t1\t1\t0\t0\t0'

expect tools/mosdepth/wasi/examples/v0.3.15.sh \
	$'chrom\tlength\tbases\tmean\tmin\tmax\nMT\t16569\t80\t0.00\t0\t1\ntotal\t16569\t80\t0.00\t0\t1' \
	$'MT\t0\t80\t1\nMT\t80\t16569\t0' \
	$'MT\t0\t4000\t0.02\nMT\t4000\t8000\t0.00'

expect tools/tree/wasi/examples/2.0.4.sh \
	"└── main.c" \
	"2 directories, 3 files" \
	'{"type":"file","name":"main.c","size":25}'

expect tools/ViralConsensus/wasi/examples/1.0.5.sh \
	"CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGCTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCTTTTAGTCGTGGGATGATCAGTGGGTAAAGG" \
	$'0\t0\t4\t0\t0\t0\t4' \
	$'0\t0\t3\t0\t0\t0\t3'

expect tools/ASTER/wasi/examples/v1.23.sh \
	"((B:0,(C:0,(E:0,D:0)0.973118:0)0.973118:0):0,A:0);" \
	"((B,(C,(E,D)0.951969:nan)0.980158:nan),A);" \
	"((B:0,(C:0,(E:0,D:0)0.84058:0)0.98374:0):0,A:0);" \
	"((B,(C,(E,D)61.9:0.287879)61.9:0.363636),A);" \
	"((B,(C,(E,D)61.9)61.9),A);"

expect tools/bedtools/wasi/examples/v2.31.0.sh \
	$'chr1\t100\t200\tgeneA\tchr1\t150\t350\tpeak1\t50' \
	$'chr1\t100\t400' \
	$'chr2\t150\t1000' \
	$'ref\t60\t120\trev4\t60\t-'

expect tools/cawlign/wasi/examples/0.1.0.sh \
	$'>partial\n----------ATCCGCGAAATGCAGTCAAATCAGGCACTAGTCAATATTCAACACTTGAATGCCAAACTATACCT---------------' \
	$'>deletion\nTGCCTGGTACATCCGCGAAATGCAGTCAAACCAGGCACTA------ATTCAACATTTGAATGCCAAACTATACCTGTTTAGCCGTGTGTA'

expect tools/fastp/wasi/examples/v1.4.0.sh \
	$'@bad_tail\nAATGGCTGCTATTCCCGGGGACACTTTGC\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIII' \
	'"passed_filter_reads": 3' \
	'"low_quality_reads": 1'

expect tools/gffread/wasi/examples/v0.12.7.sh \
	$'chr1\texample\ttranscript\t11\t90\t.\t+\t.\ttranscript_id "tx1"; gene_id "gene1"' \
	$'>tx1\nCAATTCAAAACCATGTCCGTGAGGATACCAAATTCCTCCTTATTCAGGAC'

expect tools/lsd2/wasi/examples/v.2.3.sh \
	"rate 0.0275873, tMRCA 1980 , objective function 0.0285544" \
	'C[&date="2009.78"]:18.1243'

expect tools/mummer4/wasi/examples/v4.0.0rc1.sh \
	$'>reference query 400 320\n100 300 261 61 4 4 0'

expect tools/muscle/wasi/examples/5.1.0.sh \
	$'>1aab_\nGK---GDPKKPRGKMSSYAFFVQTSREEHKKKHPDASVNFSEFSKKCSERWKTMSAKEKGKFEDMAKADKARYEREMKTY\n----------IPPKGE' \
	$'>2lef_A\nM--------HIKKPLNAFMLYMKEMRANVVAESTL--KESAAINQILGRRWHALSREEQAKYYELARKERQLHMQLYPGW\nSARDNYGKKKKRKREK'

expect tools/seqfu/wasi/examples/v1.29.0.sh \
	$'reads.fq\t3\t59\t19.67\t19\t19\t12\t21.85\t12\t28' \
	$'@read2\nAAATTTGGGCCC\n+\n##IIIIIIIIII' \
	$'@read1 \nACGTACGTACGTTTGACCA\n+\nIIIIIIIIIIIIIIIIIII'

expect tools/slivar/wasi/examples/v0.3.4.sh \
	$'chr1\t1000\t.\tA\tG\t50\tPASS\tdenovo=kid\tGT:AD:GQ\t0/1:15,14:99\t0/0:30,0:99\t0/0:28,0:99' \
	$'chr1\t3000\t.\tG\tA\t50\tPASS\trecessive=kid\tGT:AD:GQ\t1/1:0,27:81\t0/1:13,13:99\t0/1:17,12:99' \
	$'sample\tdenovo\trecessive\nkid\t1\t1'

expect tools/somalier/wasi/examples/v0.3.7.sh \
	$'child\tfather\t0.500\t0\t255\t0.901\t132' \
	$'father\tmother\t0.014\t30\t210\t0.096\t149' \
	$'sibling\tunrelated\t-0.261\t44\t162\t0.000\t135'

expect tools/strling/wasi/examples/v0.6.0.sh \
	$'chr1\t3000\t3060\tAGC\t0.00\t129.28\t29\t7\t16\t44.14\t' \
	$'nan\t6\t2\t0\t32.0\t1530' \
	$'chr1\t3000\t3060\tAGC\t\t2380\t3348\t3000\t6\t2\t37\t32'

expect tools/tn93/wasi/examples/v.1.0.11.sh \
	'"Links found" : 2' \
	"seq1,seq2,0.0171574" \
	"seq3,seq4,0.0365657"

expect tools/vidjil-algo/wasi/examples/release-2025.12.sh \
	"==> keep 1 windows in 6 reads (85.714%)" \
	"TCAAGTGAATGCGTATTAGACATGGTACCATGAACTGTCGGTAACATCAG" \
	"IGHV-example 0/GGTACC/5 IGHJ-example"

expect tools/amrfinderplus/wasi/examples/amrfinder_v4.2.7.sh \
	$'3\n58\n114' \
	$'>prot3 third protein\nMAHHHHHHVDDDDKMLEVLFQGPSG' \
	$'>prot2 geneB example protein\nMKKLLFAIPLVVPFYSHSAGNNFELDKKINE' \
	"GFF file is consistent with the proteins"

expect tools/bowtie2/wasi/examples/v2.5.5.sh \
	$'read1\t0\tchr1\t31\t42\t50M' \
	$'read2_reverse\t16\tchr1\t201\t42\t50M' \
	$'read3_mismatch\t0\tchr1\t401\t40\t50M' \
	"100.00% overall alignment rate"

expect tools/diamond/wasi/examples/v2.2.8.sh \
	$'query_protein\tMYG_ESCGI\t94.0\t151\t9\t0\t2\t152\t2\t152\t2.38e-103\t281' \
	$'query_dna\tMYG_HORSE\t100\t80\t0\t0\t1\t240\t1\t80\t2.06e-57\t161'

expect tools/hyphy/wasi/examples/2.5.57.sh \
	"Log likelihood: -1646.76" \
	"Transition/transversion rate ratio (kappa): 3.57" \
	"Branch lengths: A 0.088, B 0.110, C 0.227"

expect tools/mash/wasi/examples/v2.3.sh \
	"200       1000      genome1.fa  genome1" \
	$'genome1.fa\tgenome2.fa\t0.0261538\t0\t102/200'

expect tools/blast/wasi/examples/release/29.2.0.sh \
	$'read\trandom_dna\t98.571\t70\t1\t0\t1\t70\t61\t130\t7.37e-34\t124' \
	$'>random_dna:1-60 \nACCAGTCTTAGAATCTGATGACCGCCCGACGCAGGCGATCGCACTACTAGCCATAAGCCG' \
	$'whale_myoglobin\tmyoglobin_dna\t87.342\t79\t10\t0\t2\t80\t4\t240\t7.92e-51\t144' \
	$'whale_myoglobin_dna\tmyoglobin_dna\t86.441\t59\t8\t0\t4\t180\t4\t180\t2.76e-36\t131' \
	$'query_protein\tMYG_ESCGI\t90.196\t153\t15\t0\t1\t153\t1\t153\t8.54e-99\t269' \
	$'whale_myoglobin_dna\tMYG_ESCGI\t100.000\t60\t0\t0\t1\t180\t1\t60\t9.39e-43\t124' \
	$'read\trandom_dna\t98.571\t70\t7.37e-34'

expect tools/bedder/wasi/examples/v0.2.1.sh \
	$'chr1\t100\t200\tgeneA\t10\t+\tchr1\t80\t120\nchr1\t100\t200\tgeneA\t10\t+\tchr1\t150\t180\nchr1\t100\t200\tgeneA\t10\t+\tchr1\t190\t320\nchr1\t300\t400\tgeneB\t20\t-\tchr1\t190\t320\nchr2\t50\t150\tgeneD\t40\t+\tchr2\t140\t160' \
	$'##INFO=<ID=count,Number=1,Type=Integer,Description="Count">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t110\tv1\tA\tG\t50\tPASS\tDP=12;count=1\nchr1\t350\tv3\tG\tGTT\t60\tPASS\tDP=20;count=1\nchr1\t650\tv4\tTAC\tT\t30\tPASS\tDP=15;count=1\nchr2\t100\tv5\tA\tC\t70\tPASS\tDP=30;count=1' \
	$'chr1\t100\t200\tgeneA\t10\t+\tchr1\t80\t120\t0\nchr1\t300\t400\tgeneB\t20\t-\tchr1\t190\t320\t0\nchr1\t600\t700\tgeneC\t30\t+\tchr1\t450\t500\t100\nchr2\t50\t150\tgeneD\t40\t+\tchr2\t140\t160\t0\nchr2\t500\t650\tgeneE\t50\t-\tchr2\t700\t750\t50' \
	$'chr1\t100\t200\tgeneA\t10\t+\t15\t3\nchr1\t300\t400\tgeneB\t20\t-\t3\t1\nchr1\t600\t700\tgeneC\t30\t+\t.\t0\nchr2\t50\t150\tgeneD\t40\t+\t6\t1\nchr2\t500\t650\tgeneE\t50\t-\t.\t0'

expect tools/coverm/wasi/examples/v0.8.0.sh \
	$'genome2\t53.167923\t1.4117647\t0.669\ngenome3\t0\t0\t0\ngenome4\t0\t0\t0\ngenome5\t46.832077\t1.2435294\t0.849' \
	$'genome2~seq1\t1.4117647\t669\t12' \
	$'genome5~seq2\t1.2435294\t849\t12'

expect tools/finch/wasi/examples/v0.6.3.sh \
	'{"containment":0.8307692307692308,"jaccard":0.6952789699570815,"mashDistance":0.009435345195656784,"commonHashes":162,"totalHashes":233,"query":"ref.fa","reference":"variant.fa"}' \
	'{"containment":0.0,"jaccard":0.0,"mashDistance":1.0,"commonHashes":0,"totalHashes":375,"query":"ref.fa","reference":"other.fa"}' \
	$'ref.fa (from 1000bp)\n  Estimated # of Unique Kmers: 1103\n  Estimated Average Depth: 1x\n  Estimated % GC: 49.97619%' \
	$'other.fa (from 1000bp)\n  Estimated # of Unique Kmers: 955\n  Estimated Average Depth: 1x\n  Estimated % GC: 50.095238%'

expect tools/fq/wasi/examples/v0.12.0.sh \
	'enabled paired read validators: ["[P001] NamesValidator"]' \
	"read 100 * 2 records" \
	"fq-lint end" \
	"sampled 3/100 (3.0%) records" \
	$'@fqlib8:39:EIMYCKH:1:43:1191:4389/1\nATCACTCCCTTACCTGAGGGTTTGCTGCCCGCTTGCAACACCCCCGTTGTATTCTTCCTGATGCGTATTTGGTAACTACGGGCCCCAAAATTAATAATGAC\n+\n9681733592965859:07678246736386821276>2-237761627497513395223626.428915565466668376;96855444695467895\n@fqlib8:39:EIMYCKH:5:47:1123:5021/1\nCCCATAGCTAACTTAACCTCAGGTTGCACTAAACTACACCATCGGAGGTGACGACAAAGGCGAAAGGAGTCAGTCGTCACGAACGACGATCTTTCAGGGTG\n+\n73585;697/7941573985887273551628845827763680:392558338962016366468646:3-63413;773378658883447386915;2\n@fqlib8:39:EIMYCKH:1:17:295:8386/1\nTTGTCTGATGGGTGATGAGATTGGATAATCATCCCGGGCCTGATCTCGGGCGCGGATATTGCCAATTGGGAATCCCGAAACCTGGCCCGGTTTATTATAAG\n+\n4554359:3::28721755562:65684384355276426173784<771538=396271557796:8<584552547595468?/939757995644615\n@fqlib8:39:EIMYCKH:1:43:1191:4389/2\nAGCGCAATAGGTCGTACGCTGGGCGTCCGATAGTATGACTGACTGAATAGGTGCGTGTAGCTTAGGGAGACGTACTGCCCAGAAGTACACGTGGGAGGACA\n+\n6/58536517642<55844259/262470053851:33946.447;356635187638664888438847688124:767644148299492394577139\n@fqlib8:39:EIMYCKH:5:47:1123:5021/2\nCCACCAGTAATTTCTCCAAGACCCTTCAACTACCTTAACAGAAGGGCTCGAGGTCGAAAACTAAGCCATGAGTCGCTCGCTTTGGCAATAATAACGGGCCT\n+\n9778985437585350271257367625772673454657474:6275834;56796669456837648>65:3227;22597446563046674763638\n@fqlib8:39:EIMYCKH:1:17:295:8386/2\nAAACACTTGTTGCGAGAAGCAAGGTATGAAGGACTGCACTAACCAACATTGCTACTTAGTATAATCTAACTTACGCGCGTGGCTGTTGGAGACCTTGGGGC\n+\n58:75466.3268745668853/:5776306729686826:363472554684312886866656592459848474447375649464547595427374'

expect tools/modkit/wasi/examples/v0.6.4.sh \
	$'chrT\t1\t2\th\t1\t.\t1\t2\t255,0,0\t1\t0.00\t0\t0\t1\t0\t0\t0\t0\nchrT\t1\t2\tm\t1\t.\t1\t2\t255,0,0\t1\t100.00\t1\t0\t0\t0\t0\t0\t0\nchrT\t10\t11\th\t2\t.\t10\t11\t255,0,0\t2\t0.00\t0\t0\t2\t0\t0\t0\t0\nchrT\t10\t11\tm\t2\t.\t10\t11\t255,0,0\t2\t100.00\t2\t0\t0\t0\t0\t0\t0\nchrT\t20\t21\th\t3\t.\t20\t21\t255,0,0\t3\t100.00\t3\t0\t0\t0\t0\t0\t0\nchrT\t20\t21\tm\t3\t.\t20\t21\t255,0,0\t3\t0.00\t0\t0\t3\t0\t0\t0\t0\nchrT\t28\t29\th\t5\t.\t28\t29\t255,0,0\t5\t0.00\t0\t5\t0\t0\t0\t0\t0\nchrT\t28\t29\tm\t5\t.\t28\t29\t255,0,0\t5\t0.00\t0\t5\t0\t0\t0\t0\t0\nchrT\t39\t40\th\t6\t.\t39\t40\t255,0,0\t6\t0.00\t0\t3\t3\t0\t0\t0\t0\nchrT\t39\t40\tm\t6\t.\t39\t40\t255,0,0\t6\t50.00\t3\t3\t0\t0\t0\t0\t0\nchrT\t48\t49\th\t6\t.\t48\t49\t255,0,0\t6\t0.00\t0\t0\t6\t0\t0\t0\t0\nchrT\t48\t49\tm\t6\t.\t48\t49\t255,0,0\t6\t100.00\t6\t0\t0\t0\t0\t0\t0\nchrT\t56\t57\th\t3\t.\t56\t57\t255,0,0\t3\t0.00\t0\t0\t3\t0\t1\t0\t0\nchrT\t56\t57\tm\t3\t.\t56\t57\t255,0,0\t3\t100.00\t3\t0\t0\t0\t1\t0\t0\nchrT\t68\t69\th\t2\t.\t68\t69\t255,0,0\t2\t0.00\t0\t2\t0\t0\t1\t0\t0\nchrT\t68\t69\tm\t2\t.\t68\t69\t255,0,0\t2\t0.00\t0\t2\t0\t0\t1\t0\t0' \
	" C     -     10          0.35714287  11         0.36666667" \
	" C     h     3           0.10714286  3          0.1" \
	" C     m     15          0.53571427  16         0.53333336"

expect tools/nextclade/wasi/examples/3.30.0.sh \
	$'seqName\tclade\tqc.overallStatus\ttotalSubstitutions\ttotalDeletions\taaSubstitutions\nMN926894|MuVs/Manitoba.CAN/24.17/22[G]|316|G\tG\tgood\t48\t0\tSH:T16I,SH:T28I,SH:I32V,SH:N33T,SH:H34Y,SH:N35K,SH:Y40H,SH:S49F,SH:R50H,SH:G52S,SH:Q55H\nMN926761|MuVs/Ontario.CAN/20.17/2[K]|316|K\tK\tgood\t48\t2\tSH:Q5H,SH:P6H,SH:T16I,SH:Y19H,SH:V26I,SH:L30P,SH:N33T,SH:H34Y,SH:N35K,SH:A37S,SH:R39Q,SH:Y40H,SH:Y44H,SH:F48L,SH:S49F,SH:G52S,SH:Q55H\nOK335144|MuV/Assam/1907/2016[C]|316|C\tC\tgood\t54\t0\tSH:P7L,SH:T16I,SH:V26I,SH:T28V,SH:L30S,SH:N33T,SH:H34Y,SH:N35K,SH:Y40H,SH:A42V,SH:F48L,SH:S49F,SH:G52S,SH:Q55H' \
	$'>MN926894|MuVs/Manitoba.CAN/24.17/22[G]|316|G\nMPAIQPPLYLTFLLLILLYLIITLYVWIILTVTYKTAVRHAALYQRSFFHWSFDHSL*\n>MN926761|MuVs/Ontario.CAN/20.17/2[K]|316|K\nMPAIHHPLYLTFLLLILLHLIITLYIWTIPTITYKTSVQHAALHQRSLFRWSFDHSL*\n>OK335144|MuV/Assam/1907/2016[C]|316|C\nMPAIQPLLYLTFLLLILLYLIITLYIWVISTITYKTAVRHAVLYQRSLFRWSFDHSL*'

expect tools/salmon/wasi/examples/v2.13.0.sh \
	"indexed 3 references (k=31, m=19)" \
	$'Name\tLength\tEffectiveLength\tTPM\tNumReads\ntxA\t1000\t751.176\t600000.000000\t600.000\ntxB\t1000\t751.176\t300000.000000\t300.000\ntxC\t1000\t751.176\t100000.000000\t100.000'

expect tools/skani/wasi/examples/v0.4.0.sh \
	$'ref.fa\tstrain1.fa\t98.95\t99.38\t99.38\tref\tstrain1\nref.fa\tstrain2.fa\t95.03\t98.69\t98.69\tref\tstrain2' \
	$'3\nref.fa\nstrain1.fa\t98.95\nstrain2.fa\t95.03\t93.88'

expect tools/trim-galore/wasi/examples/v2.7.0.sh \
	"Reads with adapters:                      3 (75.0%)" \
	$'@read2\nTTGACCGTAGGCTAACGGATCCGATGCTAGCAAGTCGATCGTTAGC\n+' \
	$'@read3\nGGCATCGATCGTACGTAGCTAGCTAGCATCGATCGACTG\n+' \
	"Pairs removed:                            1 (33.3%)" \
	$'@pair1\nTGCAAGCTAGCTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n@pair3'

expect tools/yacrd/wasi/examples/v1.0.0.sh \
	$'NotBad\tread2\t60\t\nNotBad\tread3\t50\t20,0,20\nNotBad\tread5\t75\t\nNotCovered\tread6\t200\t165,35,200\nChimeric\tread4\t100\t10,45,55\nNotBad\tread1\t50\t' \
	$'>read3_20_50\nATACACGTCAGCACGAAACTTGTTGGCCCA\n>read4_0_45\nGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGATGCATACG\n>read4_55_100\nGACACTCGCTATGAATCTCTGATTTACCCACTCTGCCAAACTCCA\n>read5\nGACACTCGCTATGAATCTCTGATTTACCCACTCTGCCAAACTCCAGCGCGGTCAGTTCCATCACCCTAAGTAACC'

expect tools/fpa/wasi/examples/v0.5.1.sh \
	$'readA\t5000\t3000\t5000\t+\treadB\t6000\t0\t2000\t2000\t2000\t60\nreadB\t6000\t4500\t6000\t+\treadC\t4000\t0\t1500\t1500\t1500\t60\nreadD\t1200\t0\t1200\t+\treadA\t5000\t2000\t3200\t1200\t1200\t60\nreadC\t4000\t2800\t4000\t+\treadG\t3500\t0\t1200\t1200\t1200\t60' \
	$'H\tVN:Z:1.0\nS\treadA\t*\tLN:i:5000\nS\treadB\t*\tLN:i:6000\nS\treadC\t*\tLN:i:4000\nS\treadF\t*\tLN:i:3000\nS\treadG\t*\tLN:i:3500\nL\treadA\t+\treadB\t+\t2000M\nL\treadB\t+\treadC\t+\t1500M\nL\treadC\t+\treadF\t-\t300M\nL\treadC\t+\treadG\t+\t1200M'

expect tools/fgumi/wasi/examples/v0.9.0.sh \
	$'molA_3\t77\t*\t0\t0\t*\t*\t0\t0\tCCATGTCCGTAATGTAGGCGAAATAGTAAACCATTTTACG\tIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\tRG:Z:A\tRX:Z:ACGTACGA\nmolA_3\t141\t*\t0\t0\t*\t*\t0\t0\tCCATTGCAGCTGCCGTTGAACTTGGCTAGGTGCAACAGCT\tIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\tRG:Z:A\tRX:Z:ACGTACGA' \
	$'family_size\tcount\tfraction\tfraction_gt_or_eq_family_size\n1\t1\t0.3333333333333333\t1\n3\t1\t0.3333333333333333\t0.6666666666666666\n4\t1\t0.3333333333333333\t0.3333333333333333' \
	$'lib1:0\t77\t*\t0\t0\t*\t*\t0\t0\tCCATGTCCGTAATGTAGGCGAAATAGTAAACCATTTTACG\tNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN\tRG:Z:A\tcD:i:4\tcM:i:4\tcE:f:0.00625\tcd:B:s,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4\tce:B:s,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0\tMI:Z:0\tRX:Z:ACGTACGT\nlib1:0\t141\t*\t0\t0\t*\t*\t0\t0\tCCATTGCAGCTGCCGTTGAACTTGGCTAGGTGCAACAGCT\tNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN\tRG:Z:A\tcD:i:4\tcM:i:4\tcE:f:0\tcd:B:s,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4\tce:B:s,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0\tMI:Z:0\tRX:Z:ACGTACGT\nlib1:1\t77\t*\t0\t0\t*\t*\t0\t0\tCCATGTCCGTAATGTAGGCGAAATAGTAAACCATTTTACG\tNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN\tRG:Z:A\tcD:i:3\tcM:i:3\tcE:f:0\tcd:B:s,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3\tce:B:s,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0\tMI:Z:1\tRX:Z:TTGCATCC\nlib1:1\t141\t*\t0\t0\t*\t*\t0\t0\tCCATTGCAGCTGCCGTTGAACTTGGCTAGGTGCAACAGCT\tNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN\tRG:Z:A\tcD:i:3\tcM:i:3\tcE:f:0\tcd:B:s,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3,3\tce:B:s,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0\tMI:Z:1\tRX:Z:TTGCATCC' \
	$'@lib1:0/1\nCCATGTCCGTAANGTAGGCGAAATAGTAAACCATTTTACG\n+\nNNNNNNNNNNNN#NNNNNNNNNNNNNNNNNNNNNNNNNNN\n@lib1:0/2\nCCATTGCAGCTGCCGTTGAACTTGGCTAGGTGCAACAGCT\n+\nNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN'

expect tools/autocycler/wasi/examples/v0.8.2.sh \
	$'Cluster 001:\n  canu.fasta contig_1 (2060 bp)\n  flye.fasta contig_1 (2000 bp)\n  miniasm.fasta contig_1 (2000 bp)\n  raven.fasta contig_1 (2000 bp)\n  cluster distance: 0.0005\n  passed QC\n\nCluster 002:\n  canu.fasta contig_2 (500 bp)\n  flye.fasta contig_2 (500 bp)\n  miniasm.fasta contig_2 (500 bp)\n  raven.fasta contig_2 (500 bp)\n  cluster distance: 0\n  passed QC' \
	"canu.fasta contig_1 (2060 bp): trimmed to 2000 bp" \
	$'consensus_assembly_bases: 2500\nconsensus_assembly_unitigs: 2\nconsensus_assembly_fully_resolved: true\nconsensus_assembly_clusters:\n- length: 2000\n  unitigs: 1\n  topology: circular\n  read_depth: unavailable\n- length: 500\n  unitigs: 1\n  topology: circular\n  read_depth: unavailable' \
	$'H\tVN:Z:1.0\nS\t1\tCGGACAGCATAGGGGAGCTTCTGGGGACGGCCTCATGCACTGACCGTCGCCATCTCTCAACCCGAAGTGTCTATGACGATAATTCCTTAACTCTCCAATAGCCAAAGTGGGCGTGGCCGTTGCGCCATAAGTATCAGCTATCAAACTATATATCGAGGAATTCCCGGCGTTAGTCACTACTGCAAAAACTTGGTTCCCGCAAAGTTGTAGGTCCCCGTCTAGCTCCTGAGGTCCCTACATCTGCTATTTTAGCCCACTAAACAGAAGTTAACACCGTGCTTAATAAATTACTGATCAATTAGTCGTCGCTGTTGCGGCTGCGGGTGGGCTTGTATGCATCCTCGAAGCTCAATAGACAAGGTTACTTGTACATGCTAGTCACCATCTATCAGGTATCCACGCCGGGACCTGCTACTTGCGGCGCATTCATCCCAGTAAGCACACCATGCATCACAGGAGATGGGAGGACCCTCTTCGATTATGCGTTACACTACCATGAGTATATCGTAGAAACTAGAGGCAACCAAGACCTCCACTGGAGAGAAACCAGTATGTATCGGTTAACGCGTAACGTAATATCCCTATACAACGTCCACATAAGCAAGTCTGTTCCATTAACACATACCGTTGCGGTAGCGTACCGTCAAATGTGGGTCGGTTCACAAAGATGTCGGTTAATTACTGCAAACTTAGCTTCGTCGCGCGTCCAGGGTCGTGCCCACCACACCGAGCTTAAAGAAGTGTCCCCCGAGCATCAAGACTGCCAAACGAGACATAATCTCACTTCTGTGAACTTCGTGCCAGTAGGGTGGTTTGCTTATCACACCAGCACTGAGATTATGAGACATAACGAGAACCTAATAAGTAACAATGGAGGGTCCCGCTACGACGCAAGAAACAGATGTAGGATTGGAAAGAATAGTTGGGCGTCCTGAGAAACAGCCTACGAAGGCACACCTCCTACGTATCGATACCATTCGCTTCACCTCCAGTGGCCAGGATATGCGACGTAGGGGACTGGCTCCTGAGCTGTTTAAGCGCTTCATTCACGCGCCGTTCGTCTCAGCCGTCGCGTTATTCACGACGCGCCATTGTAGTTGTTGATTCTTGCGGAACACATAGTAGAAAGGTTTTATGACGAGAGGGTCATTTAAACATTGAAGAGGACGTCTTGTTTGGTCTGGTAACACGGACGAGGTATTGTGCCTTACTGCGGCTGCTAGACTCCTTCAAATAGGTTTAGGCAACGGCGAAAGCGTCACTGTCGCAAGGGTCGCCGCACATGTCGTTGCCTATATCCCTATTCGGCCAGTCAGAGTGGTTTATTGGGCTTACGAACACTAAGTCCAGGCGCCGCGTGGAATGTATTTGGTATTGCGCAGGAAACTTGGAGTCGTAAAACAGGACTATTTCATTGTCATCATAAGATATAGTACGGGTTTCATGGAACAGAGGGCCTCAGCATTGCCTCCCAGACTGCAGGTATCAAGGCCTGCAGCTGCAGAACCTCTTCGAATGAGTGTTCCCGAAAGTGTACATTGGTGGTGCCGGACACTCTCGCAATCCCACAGCCGCCGGACCCAGCAACGGTAAGAGACATGTTGGAGATGCATCATCCTACACCAGCCGGAACGTTTAGGCCCATGTCAATCCGTATCACCGATTCAACTTCGGAATTACAAAGGCCGGAACTTGGACTAGCTCGACCCGCGAAAAGTTACAGACCATAGCTTTTCGGGTCGCGCTCCGCGGCGTTAGGGCAATCGTAAAACTTGACCTAGGGTGCGGCCTCCTAGATGTGACGACCTAAGTTGCCACGTACCAGTACCGTGTAGTGCATTCACTACAGAACCCTTCCGATATCCAAGCAAAACTCCTCCGTCAACCTGTGCTATGGAAGCCTGCTGCTCTCCATAATTCTGAGCTACGGTATTAAGTTCGCTAGGCTTTAAGACTGGCTCTGCTAGCATATCAGTAGACGTCTTCATCGGGAACAACGA\tDP:f:4.00\tCL:Z:steelblue\nL\t1\t+\t1\t+\t0M\nL\t1\t-\t1\t-\t0M\nS\t2\tTTCAACCATTAAACGAAGCGGGGCTAGTCCCCGCCTGGGGACGGTATCCATCGTAGATCCTTAAGCGCTCGTTGAAAAAAAGGATCTACGGCAGGAGAAGAAGCGTCGTCGTCGACCTAACACTAGCCGTTCGGTAAAGTAAGGAGAACGGGGTCTTTCTCAATACAGACCCGTTACTATCGAACAGGCTTTACATGCGTTCTAAAATAAGCGCGAATCAGATGGTCACACGACCAGCAGCCGACACACATCGTAGAGCCTACACAGTGACCCGGAGGTAACTACTCTTTAAAGTGTCCACTTTCCAGAGCTTGCTAGAACGAACTCACTGATTCTGACAGGCTAGGTCGTCTTCAGGTTCAATGTTAAAATTTCGGAACTACCCGGGTTGATCCTTATTAATCAGTGTGGATTTTTGAGGCGAAACCAGAGCGGCACTGGTACCGCATAACCCCAACCGAGGATGGTCCGAGGTTACTGTCATCGCGAGAATAGCGGAG\tDP:f:4.00\tCL:Z:steelblue\nL\t2\t+\t2\t+\t0M\nL\t2\t-\t2\t-\t0M'

expect tools/chopper/wasi/examples/v0.15.0.sh \
	"Kept 4 reads out of 6 reads" \
	$'@read1\nCTGGATCCCCATGATATTCAAGAACTATACATTAAGTTGAACCTCCAGAACACATGTTTCAGTCACGTAGTGCCATCATCGATCACGGAATGTAGCATCAATGATCGAGCCGTGGAAAAAACGTGACTCGCGGACCAGCCTTTAGGTCTT\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n@read4' \
	$'@read5\nGCATTGATGAATGCGTCGTAAGTGATACTCGACGATTCTCATGCAACGAAGTTAACCTATAGTAACTTACATTTTACGCGCTAGCTTCGCTGGAACTAATATCCATGTCTCAGAACTAGCGGCCGAGAATGGGTTCCG\n+\n<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<\n@read6' \
	$'@read1\nCTGGATCCCCATGATATTCAAGAACTATACATTAAGTTGAACCTCCAGAACACATGTTTCAGTCACGTAGTGCCATCATCGATCACGGAATGTAGCATCAATGATCGAGCCGTGGAAAAAACGTGACTCGCGGACCAGCCTTTAGGTCTT\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n@read5\nGCTACTTTAAGCATTGATGAATGCGTCGTAAGTGATACTCGACGATTCTCATGCAACGAAGTTAACCTATAGTAACTTACATTTTACGCGCTAGCTTCGCTGGAACTAATATCCATGTCTCAGAACTAGCGGCCGAGAATGGGTTCCGAATCCTAAACTC' \
	"Kept 2 reads out of 6 reads"

expect tools/varlociraptor/wasi/examples/v8.13.1.sh \
	$'262\tG\tT\tabsent=0.159841\thet=14.4206\thom=71.7004\n302\tA\tG\tabsent=91.7988\thet=17.3476\thom=0.0807334' \
	$'1\t302\t.\tA\tG\t.\t.\tPROB_HOM=0.981582;PROB_HET=0.0184178;PROB_ABSENT=6.60878e-10;PROB_ARTIFACT=0\tDP:AF:SAOBS:SROBS:OBS:OOBS:SB:ROB:RPB:SCB:HE:ALB:FEB:AFD\t6:1:6V:.:1AV.p.' \
	":0:.:.:.:.:.:.:.:0.000=88.79,0.500=14.34,1.000=-2.93"

expect tools/cramino/wasi/examples/v2.0.0.sh \
	$'File name\treads.bam\nNumber of alignments\t12\n% from total reads\t91.67\nNumber of reads\t11\nYield [Gb]\t0.00\nMean coverage\t1.29\nYield [Gb] (>25kb)\t0.00\nN50\t18066\nN75\t11002\nMedian length\t11002.00\nMean length\t11780.73\nN50 aligned\t18001\nN75 aligned\t10982\nMedian length aligned\t9991.00\nMean length aligned\t10790.67\n\nMedian identity\t98.87\nMean identity\t98.05\nModal identity\t99.1' \
	$'# Normalized read count per chromosome\n\nchr1\t1.28\nchr2\t0.72' \
	$'# Histogram for read lengths:\n     0-2000 ∎∎\n  2000-4000 ∎\n  4000-6000 ∎∎\n  6000-8000 \n 8000-10000 ∎\n10000-12000 ∎\n12000-14000 ∎\n14000-16000 ∎\n16000-18000 \n18000-20000 ∎\n20000-22000 ∎\n22000-24000 \n24000-26000 \n26000-28000 \n28000-30000 ∎' \
	$'# Histogram for Phred-scaled accuracies:\n  Q0-1 \n  Q1-2 \n  Q2-3 \n  Q3-4 \n  Q4-5 \n  Q5-6 \n  Q6-7 \n  Q7-8 \n  Q8-9 \n Q9-10 \nQ10-11 ∎' \
	$'Q15-16 ∎\nQ16-17 ∎\nQ17-18 ∎\nQ18-19 ∎\nQ19-20 ∎∎\nQ20-21 ∎∎\nQ21-22 ∎\nQ22-23 ∎\nQ23-24 ∎'

expect tools/polypolish/wasi/examples/v0.7.1.sh \
	"Alignments before filtering: 66" \
	"Alignments after filtering:  48" \
	$'name\tpos\tbase\tdepth\tinvalid\tvalid\tpileup\tstatus\tnew_base\ncontig\t285\tG\t6.0\t1\t5\tCx6\tchanged\tC\ncontig\t444\tC\t6.0\t1\t5\tAx6\tchanged\tA\ncontig\t555\tG\t6.0\t1\t5\tGAx6\tchanged\tGA' \
	$'>contig polypolish\nTCATGTAGCCAGAAGGCTGCAACTCATCGACTCTATGTAGTGACCGCGTCGATGTCAAACCCCGGGGGGAGCTCAGATATCCGATACAGGGATGAAGAAATAACCTCATCCCATTGGTGACGAAAGGTTGTAAGTAGCTGGCCGCCGAGATAGCTGAGCGGCGAACCACTAGAAAAGGTTCAGACCCCGGAGCCCAGCCGTCACGATTGTCAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATACGAGTCGGTTATCTTCGGATACTGTATAGTCCCACCTGGTGATCCTATGCTTGTGAGTACCCAGAAAATAGCGACGGACCGCGGTGTTAAGTGTCGAGCTACATCACTTCTATGCGTATAAGCCCGGTTCACTACGTCCGTTCTGGCAAGCCGGGGCTAATCCGTCATTGTCAAGAGACATCTTTCGTCTCATTAGGCTACTAACGCCGCCGGGTCGTTACTCGAAAAGCAGGTGGAATTGGTGTATTCAGCTTGCTCGATTTGATCGATCTGCAAGGTGCTGTCTAGATAGATACCATGGCCCGGAAGTACGGGCTTCTGGCGCATGTCGCACTCGTCCCTGGTCACGAACTGTACAAACATTGGACACTCTTTCCCGTTCTGGTACAACAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATACGAGTCGGTTATCTTCGGATACTGTATAGTCCCACGTGGTGATCCTATGCTTGTGAGTACCCAGAAAATAGCGACGGACCGCGGTGTTAAGTGTCGAGCTACATCACTTCAATGTGCTCCAATCATGCATGAAACAGATACATCGCTTGGGCCACGTAGTCTAGAGCACACTAAATGAGACATCTTAGAGGAGATAGGCGTAGATCCGGTTACTAGCCGTGATGCAAGGTGGGGGAACGGGATGTTGTAACATGCGGGTGTGCACGCCACTAAGACGAAACCTAGTGCCTCTTGCTAGTCATTATTAGTACGAAGGGTTG'

expect tools/sylph/wasi/examples/v1.1.0.sh \
	$'reads.fq\tgenome1.fa\t78.4199\t78.4199\t98.83\t3.037\tNA-NA\tHIGH\tNA-NA\t3\t3.037\t301/434\t98.83\t0\tgenome1\nreads.fq\tgenome2.fa\t21.5801\t21.5801\t99.88\t0.836\t99.31-100.51\t0.836\t0.65-1.11\t1\t1.471\t227/416\t98.06\t0\tgenome2' \
	$'reads.fq\tgenome2.fa\t99.88\t0.836\t99.31-100.51\t0.836\t0.65-1.11\t1\t1.471\t227/416\t98.06\tgenome2\nreads.fq\tgenome1.fa\t98.83\t3.037\tNA-NA\tHIGH\tNA-NA\t3\t3.037\t301/434\t98.83\tgenome1'

expect tools/tidk/wasi/examples/v0.5.1.sh \
	$'canonical_repeat_unit\tcopies\tcopies_as_unit\tcopies_as_revcomp\nAACCCT\t240\t120\t120' \
	$'id\twindow\tforward_repeat_number\treverse_repeat_number\ttelomeric_repeat\nchr1\t240\t0\t40\tTTAGGG\nchr1\t480\t0\t40\tTTAGGG\nchr1\t720\t0\t40\tTTAGGG\nchr1\t960\t0\t0\tTTAGGG\nchr1\t1200\t40\t0\tTTAGGG\nchr1\t1440\t40\t0\tTTAGGG\nchr1\t1680\t40\t0\tTTAGGG\nchr2\t240\t0\t40\tTTAGGG\nchr2\t480\t0\t40\tTTAGGG\nchr2\t720\t0\t40\tTTAGGG\nchr2\t960\t0\t0\tTTAGGG' \
	"<path d='M20,316.9230769230769L250,316.9230769230769L480,316.9230769230769L710,440' id='chr2' class='chromosome_line' stroke='black' fill='none' stroke-width='2' transform='translate(0,0)'/>"

expect tools/rasusa/wasi/examples/5.1.1.sh \
	"Keeping 9 reads" \
	$'@read1\nCATTGGAACGATAAATGTGACCATCAT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIII\n@read2\nTGGAACGATAAATGTGACCATCAT\n+\nIIIIIIIIIIIIIIIIIIIIIIII\n@read6\nTGTGACCATCATATCGCCAATATAT\n+\nIIIIIIIIIIIIIIIIIIIIIIIII\n@read7\nGACCATCATATCGCCAATATATT\n+\nIIIIIIIIIIIIIIIIIIIIIII\n@read9\nATATATTTTGGACTATTCCCCTCA\n+\nIIIIIIIIIIIIIIIIIIIIIIII\n@read10\nGGACTATTCCCCTCAAGTCCGGA\n+\nIIIIIIIIIIIIIIIIIIIIIII\n@read11\nGACTATTCCCCTCAAGTCCGGA\n+\nIIIIIIIIIIIIIIIIIIIIII\n@read12\nTCCCCTCAAGTCCGGAGGGA\n+\nIIIIIIIIIIIIIIIIIIII\n@read14\nAGTCCGGAGGGAACTCGCAATT\n+\nIIIIIIIIIIIIIIIIIIIIII' \
	$'@read2\nTGGAACGATAAATGTGACCATCAT\n+\nIIIIIIIIIIIIIIIIIIIIIIII\n@read5\nATGTGACCATCATATCGCCAATAT\n+\nIIIIIIIIIIIIIIIIIIIIIIII\n@read9\nATATATTTTGGACTATTCCCCTCA\n+\nIIIIIIIIIIIIIIIIIIIIIIII' \
	$'read2\t0\tref\t7\t60\t24M\t*\t0\t0\tTGGAACGATAAATGTGACCATCAT\tIIIIIIIIIIIIIIIIIIIIIIII\nread3\t0\tref\t8\t60\t27M\t*\t0\t0\tGGAACGATAAATGTGACCATCATATCG\tIIIIIIIIIIIIIIIIIIIIIIIIIII\nread8\t0\tref\t33\t60\t20M\t*\t0\t0\tCGCCAATATATTTTGGACTA\tIIIIIIIIIIIIIIIIIIII\nread9\t0\tref\t38\t60\t24M\t*\t0\t0\tATATATTTTGGACTATTCCCCTCA\tIIIIIIIIIIIIIIIIIIIIIIII\nread13\t0\tref\t55\t60\t29M\t*\t0\t0\tCCCCTCAAGTCCGGAGGGAACTCGCAATT\tIIIIIIIIIIIIIIIIIIIIIIIIIIIII\nread14\t0\tref\t62\t60\t22M\t*\t0\t0\tAGTCCGGAGGGAACTCGCAATT\tIIIIIIIIIIIIIIIIIIIIII'

expect tools/nanoq/wasi/examples/0.10.0.sh \
	$'Number of reads:      6\nNumber of bases:      11450\nN50 read length:      6000' \
	$'Mean read quality:    18.83 \nMedian read quality:  17.00' \
	"> 500       4                 66.7%" \
	"> 10  4             66.7%" \
	$'"mean_quality": 23.333405,\n  "median_quality": 20.999949' \
	'"filtered": 3' \
	$'@read4 length=1500 quality=13\n@read5 length=2500 quality=21\n@read6 length=6000 quality=36'

expect tools/deacon/wasi/examples/0.20.0.sh \
	$'Index information:\n  Format: exact (minimizer set)\n  Format version: 3\n  K-mer length (k): 31\n  Window size (w): 15\n  Distinct minimizer count: 33' \
	$'@other1\nATCTTTTTCGGCTTTTTTTAGTATCCACAGAGGTTATCGACAACATTTTCACATTACCAACCCCTGTGGACAAGGTTTTTTCAACAGGTTGTCCGCTTTG\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n@other2\nGGAAAAATTCTTCCTGGGTTTGTTCTTTCCCCGCTAAAAATTGAATATCATCTATCAAAAGCACATCAACATTTCGATAGCGATTGCGGAAGTCGACGGC\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n@other3\nTTCATCCAGAACCACGATTCCCATTCTGACTGGTATTAAAATTGTTGCATCAGATGATGGAGTATCCTTTACAGGGAGTGACTCAGATATTTCTATTGAA\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII' \
	$'"seqs_in": 5,\n  "seqs_out": 3,\n  "seqs_out_proportion": 0.6,\n  "seqs_removed": 2,\n  "seqs_removed_proportion": 0.4,\n  "bp_in": 500,\n  "bp_out": 300,\n  "bp_out_proportion": 0.6,\n  "bp_removed": 200,\n  "bp_removed_proportion": 0.4' \
	$'@host1\nACGGGCAATATGTCTCTGTGTGGATTAAAAAAAGAGTGTCTGATAGCAGCTTCTGAACTGGTTACCTGCCGTGAGTAAATTAAAATTTTATTGACTTAGG\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n@host2\nCTTTTTTCTGTGTTTCCTGTACGCGTCAGCCCGCACCGTTACCTGTGGTAATGGTGATGGTGGTGGTAATGGTGGTGCTAATGCGTTTAATGGATGTTGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII'

expect tools/ferro-hgvs/wasi/examples/v1.1.0.sh \
	"NM_004333.6:c.1799T>A -> NM_004333.6:c.1799T>A" \
	"NM_000492.4:c.1521_1523delCTT -> NM_000492.4:c.1521_1523del" \
	"NP_004324.2:p.V600E -> NP_004324.2:p.Val600Glu" \
	"demo:g.14_15insA -> demo:g.19dup" \
	"demo:g.31_32insTGTG -> demo:g.24_31TG[6]"

expect tools/seqwish/wasi/examples/v0.7.12.sh \
	$'H\tVN:Z:1.0\nS\t1\tACGTTGCATGCC\nS\t2\tA\nS\t3\tCTGA\nS\t4\tT\nS\t5\tTAGGATCCGA\nS\t6\tGGTC\nS\t7\tTTACAGGCATTG\nS\t8\tG\nS\t9\tC\nL\t1\t+\t2\t+\t0M\nL\t1\t+\t8\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t3\t+\t4\t+\t0M\nL\t3\t+\t9\t+\t0M\nL\t4\t+\t5\t+\t0M\nL\t5\t+\t6\t+\t0M\nL\t5\t+\t7\t+\t0M\nL\t6\t+\t7\t+\t0M\nL\t8\t+\t3\t+\t0M\nL\t9\t+\t5\t+\t0M\nP\tref\t1+,2+,3+,4+,5+,6+,7+\t*\nP\tsnps\t1+,8+,3+,9+,5+,6+,7+\t*\nP\tdel\t1+,2+,3+,4+,5+,7+\t*' \
	$'H\tVN:Z:1.0\nS\t1\tACGTTGCATGCC\nS\t2\tACTGAT\nS\t3\tTAGGATCCGA\nS\t4\tGGTC\nS\t5\tTTACAGGCATTG\nS\t6\tGCTGAC\nL\t1\t+\t2\t+\t0M\nL\t1\t+\t6\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t3\t+\t4\t+\t0M\nL\t3\t+\t5\t+\t0M\nL\t4\t+\t5\t+\t0M\nL\t6\t+\t3\t+\t0M\nP\tref\t1+,2+,3+,4+,5+\t*\nP\tsnps\t1+,6+,3+,4+,5+\t*\nP\tdel\t1+,2+,3+,5+\t*'

expect tools/panacus/wasi/examples/v0.5.3.sh \
	$'info\tnumber-of-nodes\t9\ninfo\tnumber-of-edges\t11\ninfo\taverage-degree\t2.4444444\ninfo\tmax-degree\t4\ninfo\tmin-degree\t1\ninfo\tnumber-of-zero-degree-nodes\t0\ninfo\tnumber-of-connected-components\t1\ninfo\tlargest-component-size\t9\ninfo\tsmallest-component-size\t9\ninfo\tmedian-component-size\t9\ninfo\tlongest-node\t10\ninfo\tshortest-node\t1\ninfo\taverage-node-size\t4.888889\ninfo\tmedian-node-size\t6\ninfo\tn50-nodes\t7\ninfo\tnumber-of-basepairs\t44\ninfo\tnumber-of-groups\t5\ninfo\tnumber-of-paths\t5\ninfo\tlongest-path-in-nodes\t7\ninfo\tshortest-path-in-nodes\t5\ninfo\taverage-path-length-in-nodes\t6\ninfo\tlongest-path-in-bps\t39\ninfo\tshortest-path-in-bps\t29\ninfo\taverage-path-length-in-bps\t32.6\ninfo\tlongest-group-length-in-bps\t39-(samplec#1#chr1)\ninfo\tshortest-group-length-in-bps\t29-(sampleb#1#chr1)\ninfo\taverage-group-length-in-bps\t33\ngroup-lengths\tsamplec#1#chr1\t39\ngroup-lengths\tsampleb#2#chr1\t33\ngroup-lengths\tsamplea#1#chr1\t32\ngroup-lengths\tsamplea#2#chr1\t30\ngroup-lengths\tsampleb#1#chr1\t29' \
	$'panacus\thist\tgrowth\tgrowth\tgrowth\ncount\tbp\tbp\tbp\tbp\ncoverage\t\t1\t2\t1\nquorum\t\t0\t0\t1\n0\t0\t0\t0\t0\n1\t10\t32\t30\t32\n2\t5\t36\t32\t28\n3\t1\t39\t33\t28\n4\t0\t42\t34\t27\n5\t28\t44\t34\t27'

expect tools/gfaffix/wasi/examples/0.2.2.sh \
	$'S\t5\tAGA\nS\t4\tTTCTCA\nS\t7\tTT\nS\t6\tTAG\nS\t1\tACGT\nS\t2\tGCAT\nL\t5\t+\t7\t+\t0M' \
	$'P\tref\t1+,2+,5+,7+,4+\t*\nP\talt\t1+,2+,6+,7+,4+\t*' \
	$'2\t>2>5>7\t9\n3\t>2>6>7\t9' \
	$'>1\t>2,>3\t4\tGCAT\n<4\t<6,<5\t2\tAA'

expect tools/vcfbub/wasi/examples/v0.1.2.sh \
	'##FILTER=<ID=PASS,Description="All filters passed">' \
	$'ACGTACGT\tC\t60\t.\tLV=0\tGT\t0|1\t1|1\nchr1\t500\t>13>20\tACGT\tA\t60\t.\tLV=0\tGT\t1|1\t0|1' \
	$'chr1\t100\t>1>4\tA\tT\t60\t.\tLV=0\tGT\t0|1\t0|0\nchr1\t210\t>6>8\tG\tA\t60\t.\tLV=1;PS=>5>12\tGT\t1|0\t.|.\nchr1\t250\t>9>11\tT\tTA\t60\t.\tLV=1;PS=>5>12\tGT\t0|0\t.|.\nchr1\t500\t>13>20\tACGT\tA\t60\t.\tLV=0\tGT\t1|1\t0|1'

expect tools/bigtools/wasi/examples/v0.5.8.sh \
	$'version: 4\nisCompressed: yes\nisSwapped: 0\nprimaryDataSize: 138\nzoomLevels: 0\nchromCount: 2\nbasesCovered: 1,200\nmean: 1.4375\nmin: 0.5\nmax: 3\nstd: 0.9082434540418343' \
	$'chr2\t50\t300\t3.0\nchr2\t300\t800\t0.75' \
	$'peak1\t200\t200\t250\t1.25\t1.25\npeak2\t300\t200\t250\t0.8333333333333334\t1.25\npeak3\t800\t750\t1125\t1.40625\t1.5' \
	$'chr1\t350\t650\tpeak2'

expect tools/gofasta/wasi/examples/v2.0.0.sh \
	$'TGTTCTTACCTTTCTTTTCCAATGTTACTTGGTTCCATGCTA------TCTCTGGGACCAATGGTACTAAGAGGTTTGAT\n>gamma' \
	$'query\tmutations\nalpha\tdel:203:6|aa:S:H69-|aa:S:V70-\ngamma\taa:S:L18F|aa:S:T20N|aa:S:P26S\ndelta\taa:S:T19R'

expect tools/gsort/wasi/examples/v0.1.5.sh \
	$'chr1\t100\t200\tgeneA1\nchr1\t5000\t6000\tgeneA2\nchr2\t300\t400\tgeneB\nchr10\t500\t900\tgeneC\nchrX\t1000\t2000\tgeneD\nchrM\t1\t50\tgeneE' \
	$'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t200\t.\tA\tT\t.\t.\t.\nchr2\t300\t.\tC\tT\t.\t.\t.\nchr2\t5000\t.\tG\tGA\t.\t.\t.\nchr10\t1000\t.\tA\tG\t.\t.\t.\nchrM\t152\t.\tT\tC\t.\t.\t.'

expect tools/bioawk/wasi/examples/v1.0.sh \
	$'read1\t23\t0.521739\t40\nread2\t12\t1\t33.6667\nread3\t24\t0\t40' \
	$'>read1\nGGATCCTAGCTAGCTACGTACGT\n>read3\nTTTAAAATATATATATATATATAT' \
	$'chr1\t150\nchr1\t600\nchr2\t25'

expect tools/miniprot/wasi/examples/v0.18.sh \
	$'chr1\tminiprot\tCDS\t201\t335\t241\t+\t0\tParent=MP000001;Rank=1;Identity=1.0000;Target=Dpp3 1 45' \
	$'chr1\tminiprot\tCDS\t506\t613\t174\t+\t0\tParent=MP000001;Rank=1;Identity=1.0000;Target=Dpp3 46 80' \
	"cg:Z:45M170N35M"

expect tools/primer3/wasi/examples/v2.6.1.sh \
	$'PRIMER_LEFT_0_SEQUENCE=gtgaagcctcaggtagtgca\nPRIMER_RIGHT_0_SEQUENCE=ctctgtcgactttgccacca' \
	"LEFT PRIMER          5   20   59.68   55.00    0.00   0.00   30.14 gtgaagcctcaggtagtgca" \
	"59.678329" \
	$'Calculated thermodynamical parameters for dimer:\t16\tdS = -146.99\tdH = -50600\tdG = -5011.14\tt = 71.0918'

expect tools/prodigal/wasi/examples/v2.6.3.sh \
	$'lambda\tProdigal_v2.6.3\tCDS\t191\t736\t60.2\t+\t0\tID=1_1;partial=00;start_type=ATG;rbs_motif=GGA/GAG/AGG;rbs_spacer=5-10bp;gc_cont=0.531;conf=100.00;score=60.16' \
	$'>lambda_1 # 191 # 736 # 1 # ID=1_1;partial=00;start_type=ATG;rbs_motif=GGA/GAG/AGG;rbs_spacer=5-10bp;gc_cont=0.531\nMEVNKKQLADIFGASIRTIQNWQEQGMPVLRGGGKGNEVLYDSAAVIKWYAERDAEIENE'

expect tools/trf/wasi/examples/v4.09.1.sh \
	$'@seq1\n1 35 7 5.0 7 100 0 70 14 28 28 28 1.95 TCATCGG TCATCGGTCATCGGTCATCGGTCATCGGTCATCGG . .' \
	$'@seq3\n1 70 35 2.0 35 100 0 140 28 22 20 28 1.98 TGACTATATCCGCAAATGAAGGCTGTTCTCTGACA' \
	$'>seq1\nNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN\n' \
	$'>seq3\nNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN\nNNNNNNNNNN'

expect tools/trimal/wasi/examples/v1.5.1.sh \
	$'>Csa004271\n-----------------------------MYMAMGHFFDRDDVALKNISEYFKECSEEER' \
	$' 6 174\nCsa004271    -----------------------------MYMAMGHFFDRDDVALKNISEYFKECSEEER' \
	$'## Alignment length\t185' \
	"DIMENSIONS NTAX=6 NCHAR=185;" \
	$'      0\t\t66.66666667\t0.3333333333'

expect tools/usalign/wasi/examples/20260527.sh \
	"Aligned length= 58, RMSD=   1.93, Seq_ID=n_identical/n_aligned= 0.724" \
	$'a.pdb:_\tb.pdb:A\t0.7461\t0.7461\t1.93\t0.700\t0.700\t0.724\t60\t60\t58' \
	$'a.pdb\tb.pdb\t0.7461\t0.7461\t1.93\t0.700\t0.700\t0.724\t60\t60\t58'

expect tools/vcftools/wasi/examples/v0.1.17.sh \
	$'chr1\t400\t2\t6\tT:0.666667\tTA:0.333333' \
	$'chr1\t300\trs3\tG\tA\t99\tPASS\tDP=95\tGT:DP\t1/1:25\t0/1:24\t1/1:22\t0/1:24\nchr1\t500\trs5' \
	"After filtering, kept 3 out of a possible 5 Sites" \
	$'sample4\t2\t2.2\t4\t-0.12000'

# Should fail if we add an example but don't test it
for example in $(find tools/*/wasi/examples -name '*.sh'); do
	if [[ " $TESTED " != *" $example "* ]]; then
		FAILED=1
		echo "FAIL $example has no expected output"
	fi
done

exit $FAILED
