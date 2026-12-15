# Simulate three 100kb genomes, and 150bp reads from a sample that has genome1 at 4x coverage
# (a strain with 1% of its bases substituted) and genome2 at 1x coverage
awk '
function random(n) { seed = seed * 16807 % 2147483647; return seed % n }
function reads(genome, n,    i) {
	for (i = 0; i < n; i++)
		printf "@read%d\n%s\n+\n%s\n", ++id, substr(genome, random(99850) + 1, 150), quality > "reads.fq"
}
BEGIN {
	seed = 1
	for (g = 1; g <= 3; g++) {
		for (i = 0; i < 100000; i++)
			genome[g] = genome[g] substr("ACGT", random(4) + 1, 1)
		printf ">genome%d\n%s\n", g, genome[g] > ("genome" g ".fa")
	}
	for (i = 1; i <= 100000; i++) {
		base = substr(genome[1], i, 1)
		strain = strain (random(100) < 1 ? substr("ACGT", (index("ACGT", base) + random(3)) % 4 + 1, 1) : base)
	}
	quality = sprintf("%150s", "")
	gsub(/ /, "I", quality)
	reads(strain, 2667)
	reads(genome[2], 667)
}'

# Sketch the genomes into database.syldb and the reads into reads.fq.sylsp
sylph sketch genome1.fa genome2.fa genome3.fa reads.fq
# Which genomes are in the sample, at what abundance and ANI
sylph profile database.syldb reads.fq.sylsp
# ANI of each genome to the sample, without assigning shared k-mers to one genome
sylph query database.syldb reads.fq.sylsp
