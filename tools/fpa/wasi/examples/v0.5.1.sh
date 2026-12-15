# All-vs-all overlaps of 7 long reads in PAF, as minimap2 writes them: dovetails between the ends of two reads,
# readD contained in readA, a match inside readE and readC, readA against itself, and a 300bp overlap
tr ' ' '\t' > overlaps.paf <<'PAF'
readA 5000 3000 5000 + readB 6000 0 2000 2000 2000 60
readB 6000 4500 6000 + readC 4000 0 1500 1500 1500 60
readD 1200 0 1200 + readA 5000 2000 3200 1200 1200 60
readE 5000 1000 2000 + readC 4000 1500 2500 1000 1000 60
readA 5000 0 5000 + readA 5000 0 5000 5000 5000 60
readC 4000 3700 4000 - readF 3000 2700 3000 300 300 60
readC 4000 2800 4000 + readG 3500 0 1200 1200 1200 60
PAF

# Drop self-matches, internal matches and overlaps shorter than 500bp
fpa -i overlaps.paf drop --same-name --internalmatch --length-lower 500

# Keep the dovetails only, and also write them as an overlap graph
fpa -i overlaps.paf -o dovetails.paf drop --same-name keep --dovetail gfa -o graph.gfa
cat graph.gfa
