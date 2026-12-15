# Genes and peaks as BED, variants as VCF, and the genome file that sets the chromosome order
printf 'chr1\t1000\nchr2\t800\n' > genome.txt
printf 'chr1\t100\t200\tgeneA\t10\t+\nchr1\t300\t400\tgeneB\t20\t-\nchr1\t600\t700\tgeneC\t30\t+\nchr2\t50\t150\tgeneD\t40\t+\nchr2\t500\t650\tgeneE\t50\t-\n' > genes.bed
printf 'chr1\t80\t120\tpeak1\t5\nchr1\t150\t180\tpeak2\t7\nchr1\t190\t320\tpeak3\t3\nchr1\t450\t500\tpeak4\t9\nchr2\t10\t40\tpeak5\t4\nchr2\t140\t160\tpeak6\t6\nchr2\t700\t750\tpeak7\t8\n' > peaks.bed
printf '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n##contig=<ID=chr2,length=800>\n##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t110\tv1\tA\tG\t50\tPASS\tDP=12\nchr1\t250\tv2\tC\tT\t40\tPASS\tDP=8\nchr1\t350\tv3\tG\tGTT\t60\tPASS\tDP=20\nchr1\t650\tv4\tTAC\tT\t30\tPASS\tDP=15\nchr2\t100\tv5\tA\tC\t70\tPASS\tDP=30\nchr2\t700\tv6\tG\tA\t20\tPASS\tDP=5\n' > variants.vcf

# Each gene, once per peak that overlaps it, followed by that peak
bedder intersect -a genes.bed -b peaks.bed -g genome.txt

# Variants inside a gene. The output has the format of -a, so this is a VCF; "count" adds an INFO field.
# htslib reports on stderr that the uncompressed VCF has no index, which is fine
bedder intersect -a variants.vcf -b genes.bed -g genome.txt -c count

# The nearest peak to every gene and how far away it is (0 if they overlap)
bedder closest -a genes.bed -b peaks.bed -g genome.txt -n 1 -c dist

# Per gene, the sum and the number of the scores (column 5) of its peaks
bedder map -a genes.bed -b peaks.bed -g genome.txt -c 5 -O sum,count
