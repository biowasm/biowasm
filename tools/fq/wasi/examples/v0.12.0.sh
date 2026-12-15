# Validate a pair of FASTQ files, then generate random reads and subsample them
cat > r1.fq <<'EOF'
@read1/1
ACGTACGTAC
+
IIIIIIIIII
@read2/1
ACGTTCGXAC
+
IIIIIIIIII
@read3/1
ACGTACGTAC
+
IIIII
@read4/1
GGGGCCCCAA
+
IIIIIIIIII
EOF
cat > r2.fq <<'EOF'
@read1/2
TTGCAATGCA
+
IIIIIIIIII
@read2/2
TTGCAATGCA
+
IIIIIIIIII
@read3/2
TTGCAATGCA
+
IIIIIIIIII
@read5/2
TTGCAATGCA
+
IIIIIIIIII
EOF

# read2 has an invalid base, read3 a short quality string, and the last pair's names differ.
# Log every error instead of stopping at the first one (fq exits with 1 when it finds any)
fq lint --lint-mode log r1.fq r2.fq || true

# Generate 100 random read pairs and keep 3 of them; the seeds make both reproducible
fq generate --seed 1 --record-count 100 g1.fq g2.fq
fq subsample --seed 13 --record-count 3 --r1-dst sub1.fq --r2-dst sub2.fq g1.fq g2.fq
cat sub1.fq sub2.fq
