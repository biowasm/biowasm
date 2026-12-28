cat > genes.json <<'EOF'
[{"name": "BRCA1", "chr": "17", "length": 81189}, {"name": "TP53", "chr": "17", "length": 19149}, {"name": "CFTR", "chr": "7", "length": 188703}]
EOF

# Names of the genes on chromosome 17
jq -r '.[] | select(.chr == "17") | .name' genes.json

# Total gene length per chromosome, as tab-separated values
jq -r 'group_by(.chr)[] | [.[0].chr, (map(.length) | add)] | @tsv' genes.json

# Names that match a regular expression, read from standard input
jq -c '[.[] | select(.name | test("^[A-C]")) | .name]' < genes.json

# Functions introduced in v1.8: add/1 sums a stream of values, and skip/2 drops the first ones
jq -c '{total: add(.[].length), others: [skip(1; .[].name)]}' genes.json
