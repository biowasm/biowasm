# Signal along two chromosomes (bedGraph), the chromosome sizes, and regions of interest (BED)
printf 'chr1\t0\t100\t0.5\nchr1\t100\t250\t2\nchr1\t400\t600\t1.25\nchr2\t50\t300\t3\nchr2\t300\t800\t0.75\n' > signal.bedGraph
printf 'chr1\t1000\nchr2\t800\n' > chrom.sizes
printf 'chr1\t0\t200\tpeak1\nchr1\t350\t650\tpeak2\nchr2\t0\t800\tpeak3\n' > peaks.bed

# Convert the bedGraph to a bigWig, summarize it, and read one chromosome back
bigtools bedgraphtobigwig signal.bedGraph chrom.sizes signal.bw
bigtools bigwiginfo signal.bw
bigtools bigwigtobedgraph --chrom chr2 signal.bw -

# Signal over each region: name, size, bases covered, sum, mean over all bases, mean over covered bases
bigtools bigwigaverageoverbed signal.bw peaks.bed -

# The regions as a bigBed, and the ones that overlap chr1:300-500
bigtools bedtobigbed peaks.bed chrom.sizes peaks.bb
bigtools bigbedtobed --chrom chr1 --start 300 --end 500 peaks.bb -
