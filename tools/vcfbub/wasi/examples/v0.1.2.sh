# Bubbles as "vg deconstruct" reports them: LV is how deeply a bubble is nested and PS is the bubble around it.
# >5>12 is a top-level bubble with a 120bp allele; >6>8 and >9>11 are inside it, and >9>10 is inside >9>11
cat > var.vcf <<'VCF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
##INFO=<ID=LV,Number=1,Type=Integer,Description="Level in the snarl tree (0=top level)">
##INFO=<ID=PS,Number=1,Type=String,Description="ID of variant corresponding to parent snarl">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
VCF
tr ' ' '\t' >> var.vcf <<VCF
#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT sample1 sample2
chr1 100 >1>4 A T 60 . LV=0 GT 0|1 0|0
chr1 200 >5>12 $(printf 'ACGT%.0s' $(seq 30)) C 60 . LV=0 GT 0|1 1|1
chr1 210 >6>8 G A 60 . LV=1;PS=>5>12 GT 1|0 .|.
chr1 250 >9>11 T TA 60 . LV=1;PS=>5>12 GT 0|0 .|.
chr1 251 >9>10 A C 60 . LV=2;PS=>9>11 GT 1|0 .|.
chr1 500 >13>20 ACGT A 60 . LV=0 GT 1|1 0|1
chr1 501 >14>16 C G 60 . LV=1;PS=>13>20 GT 0|0 1|0
VCF

# Keep top-level bubbles only
vcfbub --max-level 0 --input var.vcf

# Also remove bubbles with an allele longer than 100bp, and keep the bubbles directly inside them instead
vcfbub --max-level 0 --max-allele-length 100 --input var.vcf
