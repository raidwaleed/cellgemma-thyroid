#!/bin/sh
# EXPLORATORY Round 2, attempt 3: pod bootstrap (operational helper, not part of the lock). Work dir /root/st is a link to the attached disk /workspace/st.
mkdir -p /workspace/st
ln -sfn /workspace/st /root/st
printf '%s' "$SRV" > /root/srv.py
(nohup python3 /root/srv.py "$TOK" > /root/srv.log 2>&1 &)
cat > /root/gate.sh <<'EOF'
cd /root/st
python3 -c 'import torch; ok = torch.cuda.is_available(); print("CUDA_OK" if ok else "CUDA_FAIL"); x = torch.ones(2, 2, device="cuda"); print("matmul_sum", (x @ x).sum().item())' > cuda_gate.txt 2>&1
if grep -q CUDA_OK cuda_gate.txt && grep -q "matmul_sum 8.0" cuda_gate.txt; then echo READY > ready; else echo CUDA_FAIL > ready; fi
EOF
cat > /root/watch.sh <<'EOF'
cd /root/st
until [ -f run4.sh ] && [ -f expected_sha256.txt ] && [ -f setup2.sh ] && [ -f fetch_weights.sh ] && [ -f files.txt ] && [ -f new_drug_smiles.tsv ] && [ -f new_run_conditions.tsv ] && [ -f EXPLORATORY_run_round2_runpod.py ] && [ -f cellgemma_core.py ] && [ -f run_bundle.zip ]; do sleep 1; done
sleep 1
sh run4.sh
EOF
(nohup sh /root/gate.sh > /dev/null 2>&1 &)
(nohup sh /root/watch.sh > /dev/null 2>&1 &)
sleep 2
echo "BOOT_OK $(date -u +%FT%TZ)"
df -h /workspace | tail -1
ls -la /root/st | head -3
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader
