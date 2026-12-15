# Two toy chromosomes: chr1 has 120 copies of the telomeric repeat at both ends (CCCTAA at its start, TTAGGG at its end), chr2 only at its start
telomere=$(printf 'CCCTAA%.0s' $(seq 120))
cat > genome.fa <<EOF
>chr1
${telomere}AGACTTTCAAAGATATGCTGGGTAGAGGTCGAGGTTATTATTTGTTACCAATTCTCATTGTGTTTCGGAACTTGCGTTTTAGGTATGTCTTAGTGACTCTAAATACCAAGGCAGTCCTCGATCCGTTCCTAATAAGGAATGGTGATTCCCTGTCATACCAATCTACCCCCTGTTATGCGCGTTTGTCGTTAGACCAATGTCAGCGCAGCGGCAGATCAAGCAGGAGGCGGAATGTAAACA$(printf 'TTAGGG%.0s' $(seq 120))
>chr2
${telomere}GGACTGGACAACGCTCCGATCAAGTACCTGGGGTGTGGATCATGGTCGGTGCATAGTAGTGGGCACGTACATCCTCCGTCGGTCCCCCAAGGCCGGCTCCACCTTAGCGATTCGCATAAAGGGACCATTCCCCTCGCTTTGCGTTACCAAGCACCTCTACGGGTATTGGTCACCGTTAGGATTGAGGAAAATATTTACGCAATACGAAAAGCGTCGTCTCGTATCCTCATTTATCTATCG
EOF

# Find the repeat unit, reported in its canonical form. --distance 0.5 looks at whole sequences instead of the 1% at each end
tidk explore --distance 0.5 genome.fa

# Count that repeat on both strands, in 240bp windows along each sequence
tidk search --string TTAGGG --window 240 --output genome --dir . genome.fa
cat genome_telomeric_repeat_windows.tsv

# Plot the windows as an SVG
tidk plot --tsv genome_telomeric_repeat_windows.tsv --output genome
cat genome.svg
