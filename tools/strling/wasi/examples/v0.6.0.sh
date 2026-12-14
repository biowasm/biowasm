# Find a repeat expansion in reads aligned to a 6kb reference (v0.6.0.bam, next to this file, with its index and reference)
cp "$(dirname "$0")/v0.6.0.bam" sample.bam
cp "$(dirname "$0")/v0.6.0.bam.bai" sample.bam.bai
cp "$(dirname "$0")/v0.6.0.fa" ref.fa
cp "$(dirname "$0")/v0.6.0.fa.fai" ref.fa.fai

# Extract the reads that are mostly repeats, then call expansions from them
strling extract -f ref.fa sample.bam sample.bin
strling call -f ref.fa -o sample sample.bam sample.bin
cat sample-genotype.txt
cat sample-bounds.txt
