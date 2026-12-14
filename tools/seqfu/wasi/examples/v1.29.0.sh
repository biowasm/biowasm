# Three reads in FASTQ format
printf "@read1\nACGTACGTACGTTTGACCA\n+\nIIIIIIIIIIIIIIIIIII\n@read2\nGGGCCCAAATTT\n+\nIIIIIIIIII##\n@read3\nTTTTACGTACGTACGTACGTAAAACCCC\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIII\n" > reads.fq

# Summarize read lengths, reverse complement the reads, and find the ones that contain TTGACC
seqfu stats reads.fq
seqfu rc reads.fq
seqfu grep -o TTGACC reads.fq
