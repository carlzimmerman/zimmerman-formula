#!/bin/sh
# qw8_twins.sh -- run the QW8_LAMBDA_A0 twins and controls into one capture.
# Usage: sh qw8_twins.sh   (from the lane folder or anywhere; paths are relative to this file)
set -e
cd "$(dirname "$0")"
{
  python3 twins/qw8_twins.py
  echo
  python3 twins/controls/qw8_controls.py
} > qw8_twins.out 2>&1
cat qw8_twins.out
