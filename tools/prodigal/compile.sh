#!/bin/bash

emcc *.c -o ../build/prodigal.js -O3 $EM_FLAGS
