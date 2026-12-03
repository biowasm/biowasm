# Describe a bigBed file of primers and a bigWig file of signal (v437_base.bb and v437_base.bw, next to this file)
cp "$(dirname "$0")/v437_base.bb" primers.bb
cp "$(dirname "$0")/v437_base.bw" signal.bw
bigBedInfo -chroms primers.bb
bigWigInfo -chroms signal.bw

# Turn them back into text: the primers in a region, and the signal on one chromosome
bigBedToBed -chrom=chr5 -start=1411000 -end=1412000 primers.bb stdout
bigWigToWig -chrom=chr2 signal.bw stdout
