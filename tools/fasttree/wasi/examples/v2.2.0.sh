# Build a tree from a small nucleotide alignment
printf ">a\nACGTACGTACGGATCA\n>b\nACGTACGTAAGGATCA\n>c\nACGAACGTAAGCATCA\n>d\nTCGAACGTAAGCATGA\n" > aln.fa
fasttree -nt aln.fa
