# Three sequences from TRF's own test set
cat > repeats.fa <<'EOF'
>seq1
TCATCGGTCATCGGTCATCGGTCATCGGTCATCGG
>seq2
ACCCCTCAGGGTACCCCTCAGGGTACCCCTCAGGGTACCCCTCAGGGTACCCCTCAGGGTACCCCTCAGG
GTACCCCTCAGGGT
>seq3
TGACTATATCCGCAAATGAAGGCTGTTCTCTGACATGACTATATCCGCAAATGAAGGCTGTTCTCTGACA
EOF

# Arguments: match, mismatch and indel weights, match and indel probabilities, minimum score, maximum period.
# Columns: start, end, period, copies, consensus size, % matches, % indels, score, % A/C/G/T, entropy, consensus, repeat
trf repeats.fa 2 7 7 80 10 50 500 -h -ngs
# Replace the repeats with Ns, in a file named after the arguments
trf repeats.fa 2 7 7 80 10 50 500 -h -ngs -m
cat repeats.fa.2.7.7.80.10.50.500.mask
