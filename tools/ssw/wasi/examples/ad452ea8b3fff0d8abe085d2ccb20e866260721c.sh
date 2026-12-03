# Align a read to a reference that holds it twice, the second time with mismatches (-s: SAM output)
printf '>chr1\nACGTACGTACGTACGTGGCCTTAAGGCCTTAATTTTTTTTTTGGGGGGGGGGACGTACGTACGTACGTGGCCTTCAGGCCTAAA\n' > ref.fa
printf '>read1\nACGTACGTACGTACGTGGCCTTAAGGCCTTAA\n' > query.fa

ssw -h -s -c ref.fa query.fa
