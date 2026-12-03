# Date the nodes of a tree from what is known about when its tips were sampled
printf '((A:0.12,D:0.12):0.3,(B:0.3,C:0.5):0.4);\n' > tree.newick
cat > dates.txt <<'EOF'
5
A 1999.2
B 2000.1
C l(1990.5)
D b(1998.21,2000.5)
mrca(A,B,C) u(1980)
EOF

lsd2 -i tree.newick -d dates.txt -s 1000
cat tree.newick.result.date.nexus
