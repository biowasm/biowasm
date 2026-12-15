# Genomic, coding and protein variants, two written the old way (deleted bases spelled out,
# one-letter amino acids), and one that is cut short
cat > variants.txt <<'EOF'
NC_000017.11:g.43094464del
NM_007294.4:c.5266dup
NM_004333.6:c.1799T>A
NP_004324.2:p.Val600Glu
NM_000492.4:c.1521_1523delCTT
NP_004324.2:p.V600E
NM_004333.6:c.1799T>
EOF

# Validate them: only strict HGVS passes (ferro exits with 1 when any variant fails)
ferro parse -i variants.txt || true

# Lenient mode corrects what it can and lists the corrections, here as one JSON object per line
ferro parse -i variants.txt --error-mode lenient -f json || true

# Normalizing needs the reference sequences: a folder with a FASTA file and its .fai index
# (what `samtools faidx` writes). Here, one made-up sequence of 60 bases
mkdir ref
printf '>demo\nGGCACCATGGCTGAAAAAACCTTTGTGTGTGATCGATTAGCATAAGCTTCCCGGGACGTA\n' > ref/genome.fa
printf 'demo\t60\t6\t60\t61\n' > ref/genome.fa.fai
printf 'demo:g.14del\ndemo:g.14_15insA\ndemo:g.25_26del\ndemo:g.31_32insTGTG\ndemo:g.10C>T\n' > indels.txt

# Indels move to the 3' end of a repeat and insertions that copy their neighbours become dup or
# repeat units; the last variant is rejected because base 10 of the reference is G, not C
ferro normalize --reference ref -i indels.txt -f tsv || true
