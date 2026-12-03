# Compress and index a small VCF file, then filter a region by quality and count its records
cat > calls.vcf <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	G	50	.	.
chr1	200	.	C	T	80	.	.
chr1	300	.	G	A	20	.	.
EOF

bcftools view -Oz -o calls.vcf.gz calls.vcf
bcftools index calls.vcf.gz
bcftools query -r chr1:150-350 -i 'QUAL>=60' -f '%CHROM:%POS\t%REF\t%ALT\n' calls.vcf.gz
bcftools sort calls.vcf.gz | bcftools stats - | grep '^SN'
