#!/bin/bash
# resumable: chunk k (50 lines) done when k3v_all_chunk<k>.done exists
cd "$(dirname "$0")"
for s in $(seq 0 50 783); do
  [ -f k3v_all_chunk$s.done ] && continue
  python -I k3v.py k3v_all_in.txt $s $((s+50)) --n=20 > k3v_all_chunk$s.log 2>&1 && touch k3v_all_chunk$s.done
done
echo all chunks done
