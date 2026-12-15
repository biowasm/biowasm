#!/bin/bash

WASM_FLAGS="$EM_FLAGS --preload-file PDB1.pdb@/usalign/PDB1.pdb --preload-file PDB2.pdb@/usalign/PDB2.pdb"

em++ USalign.cpp -o ../build/USalign.js -O3 -ffast-math $WASM_FLAGS
em++ TMalign.cpp -o ../build/TMalign.js -O3 -ffast-math $WASM_FLAGS
