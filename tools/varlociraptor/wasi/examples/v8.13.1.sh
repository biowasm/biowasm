# Call two candidate variants in a small BAM file: 6 read pairs from varlociraptor's test data
cp "$(dirname "$0")/v8.13.1.bam" reads.bam
cp "$(dirname "$0")/v8.13.1.bam.bai" reads.bam.bai
printf '>1\nCTCCTGAATGGCTTAGAACCCCTCATCAGCCCCTCCAAGGGGGCCTCACGGGGCGCGTTGCCAGCAGTCAGGTTCCACCCCAGTCCCAGGTACCCGGGACAAGGGCACCTCCTACCAGCCTGGGGCAGCCAAGCCCGTTATAAGACAGTCTGAGTCGGCCACGAGCCGGTGTGGGCAGGACACACACCTGCAGGACCACAGGCAGCACCAGCTCCGGGAAGCCGATGCAGTGTGCCTGGCTGTGCAGGTACTCCAGGGTGAGGTCGTACAGCTGCTCCACCAGGCCGTCCTGAAGAGCAGGAGAGAGGGCCGAGTGCATCAGGGAGAGGCTGGGGCTGGGCACTCAGGCCCCTTCCCCTCAGGCTGTCAGGGCAGCGCCATCTCCAGGGCACGGACTGCAAGGAAGGGGCTCCTGGGCCCCAGCCCTGGGAGACCATGAAGGTCCATGCTTGAACTTGGAGGATGCCAGCCCCCTCCCATCCACCTCAGCACCCCCAACCCCACCCTGGGAACTGCCCAGGCCCCTCCCCAGGAGGCCAGCCTCACCCGGTACGCCTTCTCCTGCAGGTTGACATTGGACAGCTTCAGGAT\n' > ref.fa
printf '1\t591\t3\t591\t592\n' > ref.fa.fai
printf '##fileformat=VCFv4.2\n##contig=<ID=1,length=591>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t262\t.\tG\tT\t.\t.\t.\n1\t302\t.\tA\tG\t.\t.\t.\n' > candidates.vcf
# The scenario: one diploid sample, in which a variant is absent, heterozygous or homozygous
printf 'samples:\n  sample:\n    universe: "0.0 | 0.5 | 1.0"\nevents:\n  het: "sample:0.5"\n  hom: "sample:1.0"\n' > scenario.yaml

# Estimate insert sizes and error rates from the reads, then collect what each fragment says about each candidate
varlociraptor estimate alignment-properties ref.fa --bams reads.bam > properties.json
varlociraptor preprocess variants ref.fa --alignment-properties properties.json --candidates candidates.vcf --bam reads.bam > observations.bcf

# Posterior probability of each event, PHRED-scaled: the closer to 0, the more likely
varlociraptor call variants generic --scenario scenario.yaml --obs sample=observations.bcf > calls.bcf
bcftools query -f '%POS\t%REF\t%ALT\tabsent=%PROB_ABSENT\thet=%PROB_HET\thom=%PROB_HOM\n' calls.bcf

# Keep the variants that are present, at a false discovery rate of 5%, and print their probabilities as they are
varlociraptor filter-calls control-fdr calls.bcf --events HET HOM --fdr 0.05 --mode local-smart > filtered.bcf
varlociraptor decode-phred < filtered.bcf | bcftools view -H
