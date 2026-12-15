# Generate 100 random read pairs; the seed makes it reproducible
fq generate --seed 1 --record-count 100 r1.fq r2.fq

# Validate the pair: each record is well-formed, and read names match between the two files
fq lint r1.fq r2.fq

# Keep 3 random pairs
fq subsample --seed 13 --record-count 3 --r1-dst sub1.fq --r2-dst sub2.fq r1.fq r2.fq
cat sub1.fq sub2.fq
