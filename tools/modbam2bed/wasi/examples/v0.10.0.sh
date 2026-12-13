# Count methylated CpG sites in nanopore reads (v0.10.0.bam, next to this file, with its index and reference)
cp "$(dirname "$0")/v0.10.0.bam" reads.bam
cp "$(dirname "$0")/v0.10.0.bam.bai" reads.bam.bai
cp "$(dirname "$0")/v0.10.0.fa" ref.fa

modbam2bed --cpg --extended -r ecoli1:2500-3900 ref.fa reads.bam
