# Simulate a 100kb genome and two strains of it with 1% and 5% of their bases substituted
awk '
function random(n) { seed = seed * 16807 % 2147483647; return seed % n }
function fasta(name, pct,    i, base) {
	printf ">%s\n", name > (name ".fa")
	for (i = 0; i < 100000; i++) {
		base = random(100) < pct ? (genome[i] + 1 + random(3)) % 4 : genome[i]
		printf "%s", substr("ACGT", base + 1, 1) > (name ".fa")
	}
	printf "\n" > (name ".fa")
}
BEGIN {
	seed = 1
	for (i = 0; i < 100000; i++)
		genome[i] = random(4)
	fasta("ref", 0)
	fasta("strain1", 1)
	fasta("strain2", 5)
}'

# ANI and aligned fraction of each strain against the reference
skani dist -q strain1.fa strain2.fa -r ref.fa
# All-vs-all ANI matrix
skani triangle ref.fa strain1.fa strain2.fa
