# Show the bases that differ from the first sequence of an alignment, then translate it
printf ">human\nATGGCCCTGTGGATGCGCCTC\n>mouse\nATGGCCCTGTGGATGCGCTTC\n>chicken\nATGGCTCTCTGGATCCGATCA\n" > aln.fa
goalign diff -i aln.fa
goalign translate -i aln.fa
