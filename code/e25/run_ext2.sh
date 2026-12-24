#!/bin/bash
# run_ext2.sh rowsfile tag nchunks   — starts nchunks Idle processes of std1b.exe ext2 (resumable: rerun the same command)
f=$1; tag=$2; n=$3; N=$(wc -l < $f); step=$(( (N + n - 1) / n ))
for ((s=0; s<N; s+=step)); do e=$((s+step)); if [ $e -gt $N ]; then e=$N; fi
  (./std1b.exe ext2 5 4 5 $f $s $e e2_${tag}_${s}_${e} > e2_${tag}_${s}_${e}.out 2>&1 &)
done
