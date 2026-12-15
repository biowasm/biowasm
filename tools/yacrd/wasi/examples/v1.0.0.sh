# All-vs-all overlaps of 6 reads in PAF, as minimap2 writes them, and the reads.
# read4 joins two unrelated regions (no read spans its bases 45-55) and most of read6 overlaps nothing
tr ' ' '\t' > overlaps.paf <<'PAF'
read1 50 10 50 + read2 60 0 40 40 40 255
read1 50 0 30 + read3 50 20 50 30 30 255
read2 60 15 60 + read4 100 0 45 45 45 255
read4 100 55 100 + read5 75 0 45 45 45 255
read5 75 40 75 + read6 200 0 35 35 35 255
PAF
cat > reads.fa <<'FASTA'
>read1
ATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTT
>read2
GCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGATGCATACG
>read3
GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCA
>read4
GCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGGACACTCGCTATGAATCTCTGATTTACCCACTCTGCCAAACTCCA
>read5
GACACTCGCTATGAATCTCTGATTTACCCACTCTGCCAAACTCCAGCGCGGTCAGTTCCATCACCCTAAGTAACC
>read6
CTCCAGCGCGGTCAGTTCCATCACCCTAAGTAACCGAATAATGCGTTCGCTCTATTGACTACGACGCGCTCATTCCCTTGTCGGAGAGTTATGGAACAAGGACGCTGTCTGAGACTAGAAGACAGATAGTGCACACGACCGGCGTCGGAGAAACTCTATTTGCCGCCTGACAAGTCAATGCGATCCGTAGGGGCAGCGCA
FASTA

# Report each read's type, length and uncovered regions (length,start,end)
yacrd -i overlaps.paf -o report.yacrd
cat report.yacrd

# Also cut the uncovered regions out of the reads: read4 is split in two and read6 is removed
yacrd -i overlaps.paf -o report.yacrd scrubb -i reads.fa -o reads.scrubb.fa
cat reads.scrubb.fa
