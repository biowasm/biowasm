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
	"r1.fq:6:8: [S002] AlphabetValidator: invalid sequence character: 'X'" \
	"r1.fq:10:1: [S005] ConsistentSeqQualValidator: sequence-quality scores lengths mismatch: expected 10, got 5" \
	"r1.fq:13:1: [P001] NamesValidator: names mismatch: expected '@read5', got '@read4'" \
	"read 4 * 2 records" \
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

# Should fail if we add an example but don't test it
for example in $(find tools/*/wasi/examples -name '*.sh'); do
	if [[ " $TESTED " != *" $example "* ]]; then
		FAILED=1
		echo "FAIL $example has no expected output"
	fi
done

exit $FAILED
