# Estimate coverage from a BAM index alone (v0.2.6.bam and v0.2.6.bam.bai, next to this file; the BAM only has a header)
cp "$(dirname "$0")/v0.2.6.bam" sample.bam
cp "$(dirname "$0")/v0.2.6.bam.bai" sample.bam.bai
goleft indexcov --directory out sample.bam

# Summary of the sample, then the coverage plots it made
cat out/out-indexcov.ped
ls out/*.png | head -3
