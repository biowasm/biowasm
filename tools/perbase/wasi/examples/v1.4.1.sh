# Count bases per position in a small BAM file
cp "$(dirname "$0")/v1.4.1.bam" reads.bam
cp "$(dirname "$0")/v1.4.1.bam.bai" reads.bam.bai
printf '>chrT\nACGTTGCATGCAAGTCCGATTAGCATAGGATCCAGTTCAGGCATCGATCGGATAGCTTAC\n' > ref.fa
printf 'chrT\t60\t6\t60\t61\n' > ref.fa.fai
printf 'chrT\t19\t30\n' > regions.bed

perbase base-depth --mate-fix --mate-resolution-strategy IUPAC --ref-fasta ref.fa --bed-file regions.bed reads.bam
perbase only-depth reads.bam
