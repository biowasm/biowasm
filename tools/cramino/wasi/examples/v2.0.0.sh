# Quality statistics of a small BAM file: 12 long reads, one split over two chromosomes and one unmapped
cp "$(dirname "$0")/v2.0.0.bam" reads.bam

# Number of reads, yield, N50, lengths and identity, plus the reads per chromosome
cramino --karyotype reads.bam

# The same statistics, followed by histograms of read length and of identity (as Phred scores)
cramino --hist reads.bam
