# Check how 5 samples are related, from their genotypes at 398 sites (v0.3.7.vcf.gz, next to this file, with the sites and reference)
cp "$(dirname "$0")/v0.3.7.vcf.gz" family.vcf.gz
cp "$(dirname "$0")/v0.3.7.vcf.gz.tbi" family.vcf.gz.tbi
cp "$(dirname "$0")/v0.3.7.sites.vcf" sites.vcf
cp "$(dirname "$0")/v0.3.7.fa" ref.fa
cp "$(dirname "$0")/v0.3.7.fa.fai" ref.fa.fai

# Extract each sample's genotypes at the sites, then compare every pair of samples
somalier extract -d extracted -s sites.vcf -f ref.fa family.vcf.gz
somalier relate -s sites.vcf -o family "extracted/*.somalier"
cut -f 1-7 family.pairs.tsv
