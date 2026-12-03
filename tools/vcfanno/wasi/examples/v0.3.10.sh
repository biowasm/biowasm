# Annotate variants with the ID, allele count and allele frequency of known variants (v0.3.10.vcf.gz, next to this file)
cp "$(dirname "$0")/v0.3.10.vcf.gz" known.vcf.gz
cp "$(dirname "$0")/v0.3.10.vcf.gz.tbi" known.vcf.gz.tbi
printf '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' > query.vcf
printf 'chr1\t100\t.\tA\tG\t50\tPASS\t.\nchr1\t200\t.\tC\tT\t50\tPASS\t.\nchr1\t250\t.\tT\tC\t50\tPASS\t.\n' >> query.vcf

# The frequency goes through a Lua function, which turns it into a percentage
printf 'function percent(x) return x * 100 end\n' > custom.lua
cat > conf.toml <<'EOF'
[[annotation]]
file = "known.vcf.gz"
fields = ["ID", "AC", "AF"]
names = ["known_id", "known_ac", "known_af_percent"]
ops = ["first", "first", "lua:percent(vals[1])"]
EOF

vcfanno -lua custom.lua conf.toml query.vcf
