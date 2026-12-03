# Filter reads by quality: of these four, one is low quality throughout and one has a bad tail
printf '@good1\nATATCACACCCAACCTTCAAATGCCGTGCCCTAACGCCCTAATCCTGCGC\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n@good2\nTAGGGGTTGCAGCGACCAGATGGCATCGTTAAGAACCGCCTATGGTAATC\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n@low_quality\nTAGTTGCAATGTCACAACCGCTTCCTGTGCGAGCGTCAATCCCTGCTGCG\n+\n##################################################\n@bad_tail\nAATGGCTGCTATTCCCGGGGACACTTTGCTAATCGTAAGTGGGCGTCCCG\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIII####################\n' > reads.fq

fastp -i reads.fq -o filtered.fq --cut_tail
cat filtered.fq
# How many reads passed and failed, from the report
grep -A 6 '"filtering_result"' fastp.json
