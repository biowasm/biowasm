# Show a folder's files as a tree
mkdir -p project/src project/docs
printf 'int main() { return 0; }\n' > project/src/main.c
printf '# Notes\n' > project/docs/notes.md
printf 'all:\n' > project/Makefile
tree project

# The same listing as JSON, with file sizes
tree -J -s project
