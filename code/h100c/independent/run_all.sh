#!/bin/sh
# resumable: half2b skips chunks already in out/<case>_p*.progress
cd "$(dirname "$0")"
for f in cases/*_w*.txt; do
  b=$(basename $f .txt)
  [ -f out/$b.result ] && continue
  ./half2.exe $f out/$b 3 dump > out/$b.stdout 2>&1
done
echo ALLDONE > out/ALLDONE
