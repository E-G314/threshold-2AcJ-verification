#!/bin/sh
# Reproduce pairs130.txt (Proposition 4.4) on two cores, then check it.
gcc -O3 -march=native -o search45 search45.c
./search45 5 130 2 0 > out0.txt 2> err0.txt &
./search45 5 130 2 1 > out1.txt 2> err1.txt &
wait
cat out0.txt out1.txt | sort -n -k1,1 > pairs130.txt
cat err0.txt err1.txt | sort -t= -k2 -n > search45.log
rm out0.txt out1.txt err0.txt err1.txt
python3 summary.py && python3 verify_pairs.py
