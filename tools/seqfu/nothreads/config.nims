# Copied next to SeqFu's source by compile.sh: use the stand-ins in this folder for the modules that start threads
patchFile("stdlib", "typedthreads", "../../nothreads/typedthreads")
patchFile("malebolgia", "malebolgia", "../../nothreads/malebolgia")
