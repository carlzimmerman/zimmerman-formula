#!/bin/bash
cd "$(dirname "$0")" || exit 9
bash run_make.sh
bash run_vec.sh
