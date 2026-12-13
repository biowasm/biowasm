# Depth along chrMT of a small BAM file, then mean depth in 4kb windows
cp "$(dirname "$0")/v0.3.15.bam" reads.bam
cp "$(dirname "$0")/v0.3.15.bam.bai" reads.bam.bai

mosdepth --chrom MT sample reads.bam
cat sample.mosdepth.summary.txt
gzip -dc sample.per-base.bed.gz

mosdepth --chrom MT --by 4000 --no-per-base windows reads.bam
gzip -dc windows.regions.bed.gz
