# Convert a GFF3 annotation to GTF
cat > annotation.gff <<'EOF'
##gff-version 3
chr1	example	gene	11	90	.	+	.	ID=gene1;Name=GENE1
chr1	example	mRNA	11	90	.	+	.	ID=tx1;Parent=gene1
chr1	example	exon	11	30	.	+	.	Parent=tx1
chr1	example	exon	61	90	.	+	.	Parent=tx1
EOF
gffread annotation.gff -T

# Write out the sequence of the transcript, with its two exons joined
printf '>chr1\nTTTCCTCATGCAATTCAAAACCATGTCCGTAATGTAGGCGAAATAGTAAACCATTTTACGGAGGATACCAAATTCCTCCTTATTCAGGACCTAACCTGAG\n' > genome.fa
gffread annotation.gff -g genome.fa -w transcripts.fa
cat transcripts.fa
