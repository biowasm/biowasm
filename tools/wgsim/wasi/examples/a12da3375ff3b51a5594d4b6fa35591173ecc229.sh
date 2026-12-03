# Simulate 3 read pairs from a small reference
(echo ">chr1"; yes ACGTTGCATGCCGATAGCTAGGCTAACGTAGCTAGCTAGGATCCGATCGATTAGC | head -20) > ref.fa
wgsim -N 3 -1 30 -2 30 -S 7 ref.fa r1.fq r2.fq
cat r1.fq
