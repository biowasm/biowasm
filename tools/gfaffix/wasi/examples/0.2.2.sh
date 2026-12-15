# A bubble whose two branches (nodes 2 and 3) both start with GCAT and end with TT
tr ' ' '\t' > graph.gfa <<'GFA'
H VN:Z:1.0
S 1 ACGT
S 2 GCATAGATT
S 3 GCATTAGTT
S 4 TTCTCA
L 1 + 2 + 0M
L 1 + 3 + 0M
L 2 + 4 + 0M
L 3 + 4 + 0M
P ref 1+,2+,4+ *
P alt 1+,3+,4+ *
GFA

# Collapse the shared prefix and suffix into one node each, and check that the walks still spell the same sequences
gfaffix graph.gfa --check_transformation --output_transformation transformation.tsv
cat transformation.tsv

# List the affixes that were found (the suffix TT is reported as the prefix AA of the other strand), and write the graph to a file
gfaffix graph.gfa --output_affixes affixes.tsv --output_refined refined.gfa
cat affixes.tsv
