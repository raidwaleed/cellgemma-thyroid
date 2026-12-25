#!/bin/sh
# EXPLORATORY Round 2 pod set-up (operational helper, not part of the lock). Run from /root/st. Same steps as runpod/boot.sh up to the start of generation.
cd /root/st
echo "SETUP_BEGIN $(date -u +%FT%TZ)"
(
  ok=1
  for i in 1 2 3; do
    if timeout 420 pip install -q --progress-bar off --no-input 'transformers==5.25.0' accelerate pandas; then ok=0; break; fi
    echo "pip attempt $i failed"
  done
  echo "PIP_EXIT=$ok $(date -u +%FT%TZ)"
) > pip.log 2>&1 &
sh fetch_weights.sh > fetch.log 2>&1
wait
echo "SETUP_END $(date -u +%FT%TZ)"
tail -1 pip.log
grep -E 'DL_S|SHA_S|ALL_OK|BAD' fetch.log
