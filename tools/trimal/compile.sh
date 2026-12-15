#!/bin/bash

cd source
emmake make CC=em++ LIBM="$EM_FLAGS" NAME=../../build/trimal.js NAME2=../../build/readal.js NAME3=../../build/statal.js
