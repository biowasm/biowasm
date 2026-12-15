cat > reads.fq <<'EOF'
@read1
ACGTACGTAGCTAGCTAGGATCC
+
IIIIIIIIIIIIIIIIIIIIIII
@read2
GGGCCCGGGCCC
+
IIIIIIII##II
@read3
ATATATATATATATATATTTTAAA
+
IIIIIIIIIIIIIIIIIIIIIIII
EOF
printf 'chr1\t100\t250\tpeak1\nchr1\t400\t1000\tpeak2\nchr2\t50\t75\tpeak3\n' > peaks.bed

# Name, length, GC content and mean quality of each read
bioawk -c fastx '{ print $name, length($seq), gc($seq), meanqual($qual) }' reads.fq
# Reverse complement the reads longer than 20 bp, as FASTA
bioawk -c fastx 'length($seq) > 20 { print ">" $name; print revcomp($seq) }' reads.fq
# Length of each interval
bioawk -c bed '{ print $chrom, $end - $start }' peaks.bed
