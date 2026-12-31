#!/bin/bash
# Needs python-flint and scipy. No randomness. Four cores recommended.
set -e
t=$(mktemp -d)
python3 manifolds.py; python3 check.py
for p in A B C D E G; do python3 theorems.py $p | grep certified > $t/$p & done
for d in -10 -11; do python3 theorems.py F $d | grep certified > $t/F$d & done
wait
cat $t/A $t/B $t/C $t/D $t/E $t/G $t/F-10 $t/F-11
for ds in "-16 -17 -13" "-11.8 -11.6" "-11 -10.27" "-10.265 -10"; do python3 entropy.py 24 $ds | grep "^d=" > "$t/h$ds" & done
wait
cat "$t/h-16 -17 -13" "$t/h-11.8 -11.6" "$t/h-11 -10.27" "$t/h-10.265 -10"
