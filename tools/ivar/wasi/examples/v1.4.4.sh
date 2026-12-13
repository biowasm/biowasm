# Trim primers off the reads of an amplicon (v1.4.4.bam, next to this file, with its index)
cp "$(dirname "$0")/v1.4.4.bam" reads.bam
cp "$(dirname "$0")/v1.4.4.bam.bai" reads.bam.bai
printf 'ref\t0\t20\tamplicon1_LEFT\t60\t+\nref\t100\t120\tamplicon1_RIGHT\t60\t-\n' > primers.bed
ivar trim -i reads.bam -b primers.bed -p trimmed

# Call variants and a consensus from a pileup of the same reads, as "samtools mpileup" prints it.
# With -G, new in v1.4.4, the deletion in one read counts towards the depth at position 40
printf '>ref\nCCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCTTTTAGTCGTGGGATGATCAGTGGGTAAAGG\n' > ref.fa
printf 'ref\t37\tG\t4\t....\tIIII\nref\t38\tT\t4\t....-3GTT\tIIII\nref\t39\tG\t4\t...*\tIIII\nref\t40\tT\t4\tCCC*\tIIII\nref\t41\tT\t4\t...*\tIIII\nref\t42\tG\t4\t....\tIIII\n' > reads.pileup
ivar variants -p variants -G -r ref.fa < reads.pileup
cat variants.tsv
ivar consensus -p consensus -m 1 < reads.pileup
cat consensus.fa
