# Build a covariance model from a structure-annotated alignment of five tRNAs, and describe it
cat > tRNA5.sto <<'EOF'
# STOCKHOLM 1.0

tRNA1             GCGGAUUUAGCUCAGUUGGG.AGAGCGCCAGACUGAAGAUCUGGAGGUCC
tRNA2             UCCGAUAUAGUGUAAC.GGCUAUCACAUCACGCUUUCACCGUGGAGA.CC
tRNA3             UCCGUGAUAGUUUAAU.GGUCAGAAUGGGCGCUUGUCGCGUGCCAGA.UC
tRNA4             GCUCGUAUGGCGCAGU.GGU.AGCGCAGCAGAUUGCAAAUCUGUUGGUCC
tRNA5             GGGCACAUGGCGCAGUUGGU.AGCGCGCUUCCCUUGCAAGGAAGAGGUCA
#=GC SS_cons      <<<<<<<..<<<<.........>>>>.<<<<<.......>>>>>.....<

tRNA1             UGUGUUCGAUCCACAGAAUUCGCA
tRNA2             GGGGUUCGACUCCCCGUAUCGGAG
tRNA3             GGGGUUCAAUUCCCCGUCGCGGAG
tRNA4             UUAGUUCGAUCCUGAGUGCGAGCU
tRNA5             UCGGUUCGAUUCCGGUUGCGUCCA
#=GC SS_cons      <<<<.......>>>>>>>>>>>>.
//
EOF
cmbuild tRNA5.cm tRNA5.sto
cmstat tRNA5.cm

# Align three other tRNAs to the model
cat > tRNAs.fa <<'EOF'
>mrum-tRNA.1
GGAGCUAUAGCUCAAUGGCAGAGCGUUUGGCUGACAUCCAAAAGGUUAUGGGUUCGAUUC
CCUUUAGCCCCA
>mrum-tRNA.6
GCUUCUAUGGGGUAAUCGGCAAACCCAUCGGACUUUCGAUCCGAUAAUCCGGGUUCAAAU
CCCGGUAGAAGCA
>mrum-tRNA.9
GCCGGGGUGGCUCAGCUGGUUAGAGCGCACGGCUCAUAGGGUAACUAAGCGUGCUCUGAC
UUUUUUCCUGGGAUACCGUGAGAUCGCGGGUUCGAAUCCCGCCCCCGGCA
EOF
cmalign tRNA5.cm tRNAs.fa

# Sample two sequences from the model
cmemit --seed 1 -N 2 tRNA5.cm

# Calibrate the model so that searches can report E-values, then search the tRNAs with it
cmcalibrate --seed 1 -L 0.01 tRNA5.cm
cmsearch tRNA5.cm tRNAs.fa

# The other way round: search a database of models with sequences
cmpress tRNA5.cm
cmscan tRNA5.cm tRNAs.fa

# Pull one model out of a file of models, and rewrite it in the Infernal 1.0 format
cmfetch tRNA5.cm tRNA5 > fetched.cm
cmconvert -1 fetched.cm | head -n 5
