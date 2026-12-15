#!/bin/bash

emcc src/trf.c -o ../build/trf.js -O2 $EM_FLAGS
