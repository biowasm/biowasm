# Three related sequences: "snps" differs from "ref" at two bases that are 4 bp apart, "del" lacks GGTC
cat > seqs.fa <<'EOF'
>ref
ACGTTGCATGCCACTGATTAGGATCCGAGGTCTTACAGGCATTG
>snps
ACGTTGCATGCCGCTGACTAGGATCCGAGGTCTTACAGGCATTG
>del
ACGTTGCATGCCACTGATTAGGATCCGATTACAGGCATTG
EOF

# Their pairwise alignments in PAF; seqwish reads the CIGAR in the cg:Z: tag
printf 'snps\t44\t0\t44\t+\tref\t44\t0\t44\t42\t44\t60\tcg:Z:12=1X4=1X26=\n' > alns.paf
printf 'del\t40\t0\t40\t+\tref\t44\t0\t44\t40\t44\t60\tcg:Z:28=4D12=\n' >> alns.paf
printf 'del\t40\t0\t40\t+\tsnps\t44\t0\t44\t38\t44\t60\tcg:Z:12=1X4=1X10=4D12=\n' >> alns.paf

# Induce the variation graph: each SNP becomes a bubble (nodes 2/8 and 4/9), and "del" skips node 6
seqwish -s seqs.fa -p alns.paf -g graph.gfa
cat graph.gfa

# Ignore exact matches shorter than 5 bp: the two SNPs and the 4 bp between them merge into one bubble (nodes 2/6)
seqwish -s seqs.fa -p alns.paf -k 5 -g smooth.gfa
cat smooth.gfa
