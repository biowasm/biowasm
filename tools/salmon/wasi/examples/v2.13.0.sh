# Simulate a tiny RNA-seq experiment: three 1kb transcripts, and 2x50bp read pairs
# drawn from them in a known 600:300:100 ratio (a seeded RNG keeps it reproducible)
awk '
function random(n) { seed = seed * 16807 % 2147483647; return int(seed / 2147483647 * n) }
function revcomp(s,   i, out) { for (i = length(s); i > 0; i--) out = out substr("TGCA", index("ACGT", substr(s, i, 1)), 1); return out }
BEGIN {
	seed = 2024
	split("600 300 100", counts)
	quals = sprintf("%50s", ""); gsub(/ /, "I", quals)
	for (t = 1; t <= 3; t++) {
		name = "tx" substr("ABC", t, 1)
		seq = ""
		for (i = 0; i < 1000; i++) seq = seq substr("ACGT", random(4) + 1, 1)
		print ">" name "\n" seq > "transcripts.fa"
		for (i = 0; i < counts[t]; i++) {
			fragLen = 200 + random(100)
			frag = substr(seq, random(1000 - fragLen) + 1, fragLen)
			print "@" name "_" i "/1\n" substr(frag, 1, 50) "\n+\n" quals > "reads_1.fq"
			print "@" name "_" i "/2\n" substr(revcomp(frag), 1, 50) "\n+\n" quals > "reads_2.fq"
		}
	}
}'

# Build the index, then quantify the paired-end reads (-l A auto-detects the library type)
salmon index -t transcripts.fa -i salmon_index
salmon quant -i salmon_index -l A -1 reads_1.fq -2 reads_2.fq -o quant
cat quant/quant.sf
