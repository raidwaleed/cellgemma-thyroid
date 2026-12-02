#!/bin/bash
cd /workspace/cellgemma-thyroid/diag
for spec in "c2 ACH-001307 2" "c3 ACH-001321 120"; do
  set -- $spec; c=$1; line=$2; d=$3
  ./venv_diag/bin/python fp16_localize.py --mode fp32 --tag ref --case _$c --line $line --drug-order $d > loc_fp32_$c.log 2>&1
  ./venv_diag/bin/python fp16_localize.py --mode sim --fix "mlpscale:all;ple32:all" --tag fix --case _$c --line $line --drug-order $d --compare ref_fp32_layers_$c.npz > loc_sim_fix_$c.log 2>&1
  ./venv_diag/bin/python fp16_localize.py --mode sim --tag naive --case _$c --line $line --drug-order $d > loc_sim_naive_$c.log 2>&1
done
echo ALLDONE > cases_done.txt
