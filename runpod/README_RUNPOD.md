# Runpod runner (speed test)
- speedtest_runpod.py: plain-Python port of modal_cellgemma.speedtest_remote using ../modal/cellgemma_core.py (batched, left-padded HF generate).
  On pod: python speedtest_runpod.py --work /root/st --weights /root/weights --no-download --probe 8,16 --price-per-h 2.19
  needs in --work: cellgemma_core.py, run_bundle.zip, pilot_raw_outputs.csv; pip: transformers==5.25.0 accelerate pandas.
- fetch_weights.sh: parallel ranged curl download of the pinned revision + sha256 check (files.txt = HF sizes/sha256).
- xfer/: base64 chunks used to push files through exec-pod env vars (max 4 $file args per call). Rebuildable.
Results: ../results/runpod_speedtest/ (SUMMARY.md).
