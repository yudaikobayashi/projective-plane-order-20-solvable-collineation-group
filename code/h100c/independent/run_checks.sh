#!/bin/sh
# resumable per case: row dump (forward order), reversed-order dump, Aut closure, Python row-2 check
cd "$(dirname "$0")"
for f in cases/*_w*.txt; do
  b=$(basename $f .txt)
  [ -f rowsdump/$b.result ] || { rm -f rowsdump/$b.rows rowsdump/${b}_p0.progress; ./half2.exe $f rowsdump/$b 1 rows > /dev/null; touch rowsdump/$b.rows; }
  [ -f rowsdump/$b.aut ] || python autcheck.py $b > rowsdump/$b.aut
  [ -f rowsdump/$b.xcheck ] || python xcheck.py $b > /dev/null
  echo "$b fwd $(cat rowsdump/$b.rows 2>/dev/null | wc -l) | $(cat rowsdump/$b.aut) | $(cat rowsdump/$b.xcheck)" >> checks_summary.txt
done
echo CHECKSDONE >> checks_summary.txt
