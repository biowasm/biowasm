# Summarize a FASTA file and reverse-complement it
printf ">a\nACGTNN\n>b\nGGCC\n" > seqs.fa
seqkit stats seqs.fa
seqkit seq -r -p seqs.fa
