# Variants called in a child and both parents, and the pedigree that says who is who
cat > trio.vcf <<END
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	kid	mom	dad
chr1	1000	.	A	G	50	PASS	.	GT:AD:GQ	0/1:15,14:99	0/0:30,0:99	0/0:28,0:99
chr1	2000	.	C	T	50	PASS	.	GT:AD:GQ	0/1:12,16:99	0/1:14,15:99	0/0:31,0:99
chr1	3000	.	G	A	50	PASS	.	GT:AD:GQ	1/1:0,27:81	0/1:13,13:99	0/1:17,12:99
chr1	4000	.	T	C	50	PASS	.	GT:AD:GQ	0/1:9,2:8	0/0:25,0:75	0/0:22,0:66
END
cat > trio.ped <<END
fam1	kid	dad	mom	1	2
fam1	dad	0	0	1	1
fam1	mom	0	0	2	1
END

# Keep variants that are de novo or recessive in the kid; each expression is JavaScript
slivar expr --vcf trio.vcf --ped trio.ped --pass-only \
	--trio "denovo:kid.het && mom.hom_ref && dad.hom_ref && kid.GQ > 20" \
	--trio "recessive:kid.hom_alt && mom.het && dad.het" \
	-o filtered.vcf
grep -v "^##" filtered.vcf
