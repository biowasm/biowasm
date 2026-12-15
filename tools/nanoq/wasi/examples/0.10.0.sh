# Six reads of different lengths (bp) and qualities (Q)
awk 'BEGIN {
	n = split("150 400 900 1500 2500 6000", length_of)
	split("28 9 6 13 21 36", quality_of)
	for (i = 1; i <= n; i++) {
		seq = qual = ""
		for (j = 0; j < length_of[i]; j++) {
			seq = seq substr("ACGT", j % 4 + 1, 1)
			qual = qual sprintf("%c", 33 + quality_of[i])
		}
		printf "@read%d length=%d quality=%d\n%s\n+\n%s\n", i, length_of[i], quality_of[i], seq, qual
	}
}' > reads.fq

# Summary statistics, with the tables of reads above each length and quality threshold
nanoq -i reads.fq -s -vv

# Keep the reads of at least 500 bp and Q10, and report the statistics of those as JSON
nanoq -i reads.fq -l 500 -q 10 -o filtered.fq -s --json
grep '^@read' filtered.fq
