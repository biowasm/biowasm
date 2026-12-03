# Find where genes and peaks overlap, and by how much
printf 'chr1\t100\t200\tgeneA\nchr1\t300\t400\tgeneB\nchr2\t50\t150\tgeneC\n' > genes.bed
printf 'chr1\t150\t350\tpeak1\nchr2\t500\t600\tpeak2\n' > peaks.bed
bedtools intersect -a genes.bed -b peaks.bed -wo

# Sort intervals, then merge the ones that overlap
printf 'chr1\t300\t400\nchr1\t100\t250\nchr1\t200\t320\n' > regions.bed
bedtools sort -i regions.bed | bedtools merge

# The parts of a genome that the genes don't cover
printf 'chr1\t1000\nchr2\t1000\n' > genome.txt
bedtools complement -i genes.bed -g genome.txt

# Turn the reads of a BAM file (v2.31.0.bam, next to this file) into intervals
cp "$(dirname "$0")/v2.31.0.bam" reads.bam
bedtools bamtobed -i reads.bam
