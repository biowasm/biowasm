# Check that variant names follow the HGVS rules: genomic, coding and protein variants
printf 'NC_000017.11:g.43094464del\nNM_007294.4:c.5266dup\nNM_004333.6:c.1799T>A\nNP_004324.2:p.Val600Glu\n' > variants.txt
ferro parse -i variants.txt

# Lenient mode rewrites names written the old way (deleted or duplicated bases spelled out,
# one-letter amino acids) and says what it changed
printf 'NM_000492.4:c.1521_1523delCTT\nNP_004324.2:p.V600E\nNM_007294.4:c.5266dupC\n' > old.txt
ferro parse -i old.txt --error-mode lenient

# Normalizing needs the reference sequences: a folder with a FASTA file and its .fai index
# (what `samtools faidx` writes). Here, one made-up sequence of 60 bases
mkdir ref
printf '>demo\nGGCACCATGGCTGAAAAAACCTTTGTGTGTGATCGATTAGCATAAGCTTCCCGGGACGTA\n' > ref/genome.fa
printf 'demo\t60\t6\t60\t61\n' > ref/genome.fa.fai
printf 'demo:g.14del\ndemo:g.14_15insA\ndemo:g.25_26del\ndemo:g.31_32insTGTG\n' > indels.txt

# Indels move to the 3' end of a repeat, and insertions that copy their neighbours become a dup or a repeat unit
ferro normalize --reference ref -i indels.txt
