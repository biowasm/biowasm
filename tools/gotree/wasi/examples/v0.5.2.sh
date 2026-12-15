# Root a tree on an outgroup, then list each tip's distance to the root and draw the tree
echo "((human:0.02,chimp:0.03):0.05,(mouse:0.3,rat:0.28):0.2,chicken:0.6);" > tree.nw
gotree reroot outgroup -i tree.nw -o rooted.nw chicken
gotree stats tips -i rooted.nw
gotree draw text -i rooted.nw -w 50
