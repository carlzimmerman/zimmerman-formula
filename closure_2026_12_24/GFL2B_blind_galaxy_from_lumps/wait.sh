#!/bin/bash
# waits until N more lines like PATTERN stand in the logs than now, or three hours
cd "$(dirname "$0")/../../_external_data/gfl2b"; n0=$(cat log_run_* | grep -cE "$2"); for i in $(seq 360); do sleep 30; [ $(cat log_run_* | grep -cE "$2") -ge $((n0+$1)) ] && break; done; echo done
