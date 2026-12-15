cat > samples.vcf <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##INFO=<ID=DP,Number=1,Type=Integer,Description="Total depth">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	sample1	sample2	sample3	sample4
chr1	100	rs1	A	G	50	PASS	DP=80	GT:DP	0/1:20	0/0:22	1/1:18	0/1:20
chr1	200	rs2	C	T	12	PASS	DP=31	GT:DP	0/0:8	0/0:9	0/1:7	0/0:7
chr1	300	rs3	G	A	99	PASS	DP=95	GT:DP	1/1:25	0/1:24	1/1:22	0/1:24
chr1	400	rs4	T	TA	60	PASS	DP=70	GT:DP	0/1:17	0/1:19	0/0:16	./.:18
chr1	500	rs5	G	C	45	PASS	DP=64	GT:DP	0/0:15	1/1:17	0/1:16	0/0:16
EOF

# Allele frequencies at each site
vcftools --vcf samples.vcf --freq --stdout
# Keep SNPs with a quality of at least 30 and a minor allele frequency of at least 0.25
vcftools --vcf samples.vcf --remove-indels --minQ 30 --maf 0.25 --recode --recode-INFO-all --stdout
# Heterozygosity of each sample
vcftools --vcf samples.vcf --het --stdout
