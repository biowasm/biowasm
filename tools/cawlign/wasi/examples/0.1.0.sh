# Align two sequences to a reference: one covers part of it with 2 mismatches, the other has a 6-base deletion
printf '>reference\nTGCCTGGTACATCCGCGAAATGCAGTCAAACCAGGCACTAGTCAATATTCAACATTTGAATGCCAAACTATACCTGTTTAGCCGTGTGTA\n' > reference.fa
printf '>partial\nATCCGCGAAATGCAGTCAAATCAGGCACTAGTCAATATTCAACACTTGAATGCCAAACTATACCT\n>deletion\nTGCCTGGTACATCCGCGAAATGCAGTCAAACCAGGCACTAATTCAACATTTGAATGCCAAACTATACCTGTTTAGCCGTGTGTA\n' > sequences.fa

cawlign -r reference.fa -o aligned.fa sequences.fa
cat aligned.fa
