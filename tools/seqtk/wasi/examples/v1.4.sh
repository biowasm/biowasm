# Reverse-complement a FASTQ file as FASTA, then count its bases
printf "@r1\nACGTTGCA\n+\nIIIIIIII\n@r2\nGGGTTTAA\n+\nIIIIIIII\n" > reads.fq
seqtk seq -r -A reads.fq
seqtk comp reads.fq
