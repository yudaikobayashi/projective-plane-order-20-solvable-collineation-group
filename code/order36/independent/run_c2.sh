#!/bin/bash
# stage C, K-bar = Z6, 4 workers on disjoint ranges (resumable via done files)
cd "$(dirname "$0")"
./stg_run.exe stagec 9 Z36 x b_m9.txt c_done/Z6_a.done 0 24 >> c_done/Z6_a.log 2>&1 &
./stg_run.exe stagec 9 Z36 x b_m9.txt c_done/Z6_c.done 24 48 >> c_done/Z6_c.log 2>&1 &
./stg_run.exe stagec 9 Z36 x b_m9.txt c_done/Z6_b.done 48 72 >> c_done/Z6_b.log 2>&1 &
./stg_run.exe stagec 9 Z36 x b_m9.txt c_done/Z6_d.done 72 96 >> c_done/Z6_d.log 2>&1 &
wait
