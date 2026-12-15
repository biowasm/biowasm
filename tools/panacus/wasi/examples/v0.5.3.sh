# A pangenome graph of 5 haplotypes from 3 samples (P and W lines): 2 SNPs, 2 indels and a tail only sampleC has
cat > graph.gfa <<'EOF'
H	VN:Z:1.1
S	1	GATTACA
S	2	T
S	3	C
S	4	GGCATTAG
S	5	AAC
S	6	TTGACCA
S	7	G
S	8	CATCAT
S	9	ACGTACGTAC
L	1	+	2	+	0M
L	1	+	3	+	0M
L	2	+	4	+	0M
L	3	+	4	+	0M
L	4	+	5	+	0M
L	4	+	6	+	0M
L	5	+	6	+	0M
L	6	+	7	+	0M
L	6	+	8	+	0M
L	7	+	8	+	0M
L	8	+	9	+	0M
P	sampleA#1#chr1	1+,2+,4+,5+,6+,8+	*
P	sampleA#2#chr1	1+,3+,4+,6+,7+,8+	*
P	sampleB#1#chr1	1+,2+,4+,6+,8+	*
W	sampleB	2	chr1	0	33	>1>3>4>5>6>7>8
W	sampleC	1	chr1	0	39	>1>2>4>6>8>9
EOF

# Graph and path statistics
panacus info graph.gfa
# Coverage histogram in bp, and growth curves: pangenome, shared by >= 2 haplotypes, and core (in all haplotypes)
panacus histgrowth --count bp --coverage 1,2,1 --quorum 0,0,1 --hist graph.gfa
