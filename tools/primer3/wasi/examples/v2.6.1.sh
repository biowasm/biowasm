# Primer3's own example: pick primers that amplify 75 to 150 bp of this sequence
cat > input.txt <<'EOF'
SEQUENCE_ID=example
SEQUENCE_TEMPLATE=tattggtgaagcctcaggtagtgcagaatatgaaacttcaggatccagtgggcatgctactggtagtgctgccggccttacaggcattatggtggcaaagtcgacagagttta
PRIMER_TASK=generic
PRIMER_PICK_LEFT_PRIMER=1
PRIMER_PICK_INTERNAL_OLIGO=0
PRIMER_PICK_RIGHT_PRIMER=1
PRIMER_OPT_SIZE=20
PRIMER_MIN_SIZE=18
PRIMER_MAX_SIZE=22
PRIMER_PRODUCT_SIZE_RANGE=75-150
PRIMER_EXPLAIN_FLAG=1
=
EOF

# Primer pairs as "TAG=VALUE" lines
primer3_core input.txt
# Same primers as a report
primer3_core --format_output input.txt
# Melting temperature of the best left primer
oligotm gtgaagcctcaggtagtgca
# Does this oligo fold into a hairpin?
ntthal -a HAIRPIN -s1 CCGCAGTAAGCTGCGG
