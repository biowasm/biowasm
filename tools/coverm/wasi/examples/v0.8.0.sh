# Coverage of genomes and contigs in a small BAM file: 24 reads mapped to 2 of 6 genomes
cp "$(dirname "$0")/v0.8.0.bam" sample.bam

# Contigs are named "genome~contig": "-s ~" tells CoverM which genome each contig belongs to
coverm genome -b sample.bam -s '~' -m relative_abundance mean covered_fraction
coverm contig -b sample.bam -m mean covered_bases count
