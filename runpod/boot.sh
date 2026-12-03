#!/bin/sh
# usage: sh boot.sh SHARD NSHARDS PRICE [GRID] [RUN_ID]   (run from /root/st)
cd /root/st
echo "BOOT $(date -u +%FT%TZ)"
(pip install -q --progress-bar off 'transformers==5.25.0' accelerate pandas > pip.log 2>&1; echo "PIP_EXIT=$? $(date -u +%FT%TZ)" >> pip.log) &
sh fetch_weights.sh > fetch.log 2>&1
wait
echo "SETUP_END $(date -u +%FT%TZ)"; tail -1 pip.log; grep -E 'DL_S|ALL_OK' fetch.log
grep -q 'ALL_OK=1' fetch.log || { echo "FETCH FAILED"; exit 1; }
grep -q 'PIP_EXIT=0' pip.log || { echo "PIP FAILED"; exit 1; }
python -u run_shard_runpod.py --work /root/st --weights /root/weights --shard $1 --n-shards $2 --cpb 16 --price-per-h $3 --grid ${4:-tierA} --run-id ${5:-tierA_runpod} > run.log 2>&1
echo "RUN_EXIT=$? $(date -u +%FT%TZ)"
