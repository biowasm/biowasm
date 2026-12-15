# Sort a BED file and a VCF file by chromosome (in the order of the genome file), then by position
printf 'chr1\t248956422\nchr2\t242193529\nchr10\t133797422\nchrX\t156040895\nchrM\t16569\n' > genome.txt
printf 'chrX\t1000\t2000\tgeneD\nchr10\t500\t900\tgeneC\nchr2\t300\t400\tgeneB\nchr1\t5000\t6000\tgeneA2\nchrM\t1\t50\tgeneE\nchr1\t100\t200\tgeneA1\n' > genes.bed
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchrM\t152\t.\tT\tC\t.\t.\t.\nchr10\t1000\t.\tA\tG\t.\t.\t.\nchr2\t5000\t.\tG\tGA\t.\t.\t.\nchr2\t300\t.\tC\tT\t.\t.\t.\nchr1\t200\t.\tA\tT\t.\t.\t.\n' > variants.vcf
gsort genes.bed genome.txt
gsort variants.vcf genome.txt
