# Compress a small BED file, index it and query a region
# Since v1.23, tabix skips comment lines anywhere in the file, not just at the top
printf "chr1\t100\t200\tA\n# a comment\nchr1\t300\t400\tB\nchr2\t50\t60\tC\n" > regions.bed
bgzip regions.bed
tabix -p bed regions.bed.gz
tabix regions.bed.gz chr1:250-350
htsfile regions.bed.gz
