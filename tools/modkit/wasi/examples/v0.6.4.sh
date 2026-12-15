# Count the 5mC and 5hmC calls at each CpG of a small modBAM, then summarize all of its calls
cp "$(dirname "$0")/v0.6.4.bam" reads.bam
cp "$(dirname "$0")/v0.6.4.bam.bai" reads.bam.bai
printf '>chrT\nACGTTAGCATCGGATTACAGCGTTAACTCGATAGGCATACGTTCAGGACGATTACACGTAGCTAAGTCCGATAGCATGCA\n' > ref.fa
printf 'chrT\t80\t6\t80\t81\n' > ref.fa.fai

modkit pileup reads.bam - --ref ref.fa --cpg --modified-bases 5mC 5hmC --combine-strands
modkit modbam summary reads.bam
