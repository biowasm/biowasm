# AMRFinderPlus runs these helper programs on its input. Check that a protein file is valid
cat > proteins.fa <<'EOF'
>prot1 first protein
MSIQHFRVALIPFFAAFCLPVFAHPETLVKVKDAEDQLGARVGYIELDLNSGKILESF
>prot2 second protein
MKKLLFAIPLVVPFYSHSAGNNFELDKKINE
>prot3 third protein
MAHHHHHHVDDDDKMLEVLFQGPSG
EOF
fasta_check proteins.fa -aa

# Split it into two files
mkdir parts
fasta2parts proteins.fa 2 parts
cat parts/2

# Pull out one protein and give it a gene symbol and a product name
printf 'prot2 geneB example protein\n' > targets.txt
fasta_extract proteins.fa targets.txt -aa

# Check an annotation file against the proteins
printf '##gff-version 3\ncontig1\t.\tCDS\t101\t277\t.\t+\t0\tName=prot1\ncontig1\t.\tCDS\t401\t496\t.\t-\t0\tName=prot2\ncontig1\t.\tCDS\t601\t678\t.\t+\t0\tName=prot3\n' > proteins.gff
gff_check proteins.gff -prot proteins.fa -gfftype standard && echo "GFF file is consistent with the proteins"
