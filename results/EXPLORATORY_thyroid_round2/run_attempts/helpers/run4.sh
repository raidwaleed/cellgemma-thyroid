#!/bin/sh
# EXPLORATORY Round 2, attempt 3: one detached chain on the pod (hash check -> set-up -> prompt re-check -> generation -> result hashes). Operational helper, not part of the lock.
cd /root/st
echo "CHAIN_BEGIN $(date -u +%FT%TZ)" > chain.log
sha256sum -c expected_sha256.txt >> chain.log 2>&1 || { echo "HASH_FAIL $(date -u +%FT%TZ)" >> chain.log; exit 1; }
sh setup2.sh > setup.log 2>&1
grep -q 'PIP_EXIT=0' pip.log && grep -q 'ALL_OK=1' fetch.log || { echo "SETUP_FAIL $(date -u +%FT%TZ)" >> chain.log; exit 1; }
echo "SETUP_OK $(date -u +%FT%TZ)" >> chain.log
python3 -c "import sys,transformers,torch,pandas; print(sys.version.split()[0], 'transformers', transformers.__version__, 'torch', torch.__version__, 'pandas', pandas.__version__, 'cuda', torch.cuda.is_available())" > versions.txt 2>&1
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader >> versions.txt
python3 -u EXPLORATORY_run_round2_runpod.py --plan --work /root/st > plan_on_pod.log 2>&1 || { echo "PLAN_FAIL $(date -u +%FT%TZ)" >> chain.log; exit 1; }
echo "PLAN_OK $(date -u +%FT%TZ)" >> chain.log
python3 -u EXPLORATORY_run_round2_runpod.py --work /root/st --weights /root/weights --cpb 16 --price-per-h 2.19 > run.log 2>&1
rc=$?
sha256sum EXPLORATORY_round2/shards/shard_00.n01.csv EXPLORATORY_round2/shards/shard_00.n01.state.json > result_sha256.txt 2>&1
echo "RUN_EXIT=$rc $(date -u +%FT%TZ)" >> chain.log
