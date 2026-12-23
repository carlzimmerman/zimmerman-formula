#!/bin/sh
# wait for the finished download, then everything that must be written before E's speeds are graded
until [ -f ../../../_external_data/ldr3_zpix_2026_12_22/COMPLETE.txt ]; do sleep 20; done
sh runE1.sh && python3 s21_final.py forecast > cache/log_fc 2>&1
md5 -q *.py | md5 > cache/final_programs_md5.txt; date >> cache/final_programs_md5.txt
