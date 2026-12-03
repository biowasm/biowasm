# List and unpack a zip file (v3.7.2.zip, next to this file)
cp "$(dirname "$0")/v3.7.2.zip" archive.zip
bsdunzip -l archive.zip
bsdunzip archive.zip
cat notes/readme.txt

# Print one file without unpacking the rest
bsdunzip -p archive.zip notes/seqs.fa
