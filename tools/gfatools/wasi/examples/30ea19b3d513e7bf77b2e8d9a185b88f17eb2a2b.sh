# Summarize a small graph and write its segments as FASTA
printf "S\ts1\tACGT\nS\ts2\tGGCC\nL\ts1\t+\ts2\t+\t0M\n" > graph.gfa
gfatools stat graph.gfa
gfatools gfa2fa graph.gfa
