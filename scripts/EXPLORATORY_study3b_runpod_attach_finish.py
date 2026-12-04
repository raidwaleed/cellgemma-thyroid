#!/usr/bin/env python3
"""
Re-attach to the live Study #3B Runpod pod (in safe <8 min polling windows so
shell timeouts never interrupt teardown), download & SHA-256 verify outputs
once DONE, IMMEDIATELY delete the pod, verify 0 pods remain, and write redacted
results/EXPLORATORY_study3_full_scope_multiomic/run_state.json.
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import subprocess
import sys
import time
import urllib.request
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRATCH_STAGING = (
    Path("/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox")
    / "b24fe4fb-30d4-4d58-b1f7-854d8f9d4707"
    / "scratch"
    / "study3b_runpod_staging"
)
OUT_DIR = REPO_ROOT / "results" / "EXPLORATORY_study3_full_scope_multiomic"
LOCAL_CSV = OUT_DIR / "EXPLORATORY_study3b_cellgemma_raw_outputs.csv"
LOCAL_STATE = OUT_DIR / "run_state.json"

RUNPODCTL = "/go/bin/runpodctl"
USD_PER_HR = 2.19
APPROVED_CAP_USD = 1.50


def utc_now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def http_json(url: str, timeout: int = 25) -> Any:
    req = urllib.request.Request(url, headers={"User-Agent": "curl/8.5.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


def http_download(url: str, dst: Path, timeout: int = 90) -> int:
    req = urllib.request.Request(url, headers={"User-Agent": "curl/8.5.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r, open(dst, "wb") as f:
        tot = 0
        while True:
            ch = r.read(1 << 18)
            if not ch:
                break
            f.write(ch)
            tot += len(ch)
    return tot


def parse_created_utc(created_str: str) -> float:
    # Example: "2026-12-04 19:03:18.582 +0000 UTC"
    clean = created_str.replace(" +0000 UTC", "+00:00").replace(" ", "T", 1)
    return datetime.datetime.fromisoformat(clean).timestamp()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-wait-s", type=int, default=450)
    args = parser.parse_args()

    lst = json.loads(subprocess.run([RUNPODCTL, "pod", "list"], capture_output=True, text=True, check=True).stdout.strip() or "[]")
    if not lst:
        print("[ATTACH] No running pods found.")
        return
    pod_id = lst[0]["id"]
    info = json.loads(subprocess.run([RUNPODCTL, "pod", "get", pod_id], capture_output=True, text=True, check=True).stdout)
    token = info["env"]["JOB_TOKEN"]  # Never printed!
    created_str = info.get("createdAt", "")
    t_created = parse_created_utc(created_str) if created_str else time.time()
    created_iso = datetime.datetime.fromtimestamp(t_created, tz=datetime.timezone.utc).isoformat(timespec="seconds")
    base_url = f"https://{pod_id}-8000.proxy.runpod.net/{token}"

    t0 = time.time()
    last_line = ""
    finished_state = None
    while (time.time() - t0) < args.max_wait_s:
        try:
            st_resp = http_json(base_url + "/status")
        except Exception as e:
            print(f"[POLL] transient error: {e}", flush=True)
            time.sleep(20)
            continue
        st = st_resp.get("status", {})
        tail = st_resp.get("log_tail", [])
        state = st.get("state", "UNKNOWN")
        wall_m = (time.time() - t_created) / 60.0
        newest = tail[-1] if tail else ""
        if newest != last_line:
            print(f"[POLL {wall_m:.1f}m | {state}] {newest}", flush=True)
            last_line = newest
        else:
            print(f"[POLL {wall_m:.1f}m | {state}] done={st.get('done',0)}/{st.get('total','?')} peak={st.get('peak_mem_gb','?')}GB eta={st.get('eta_s',0)/60:.1f}m", flush=True)
        if state in ("DONE", "TIME_STOPPED"):
            finished_state = state
            break
        if any("Traceback (most recent call last):" in ln for ln in tail):
            print("[ERROR] Worker traceback detected! Tearing down pod immediately.", flush=True)
            subprocess.run([RUNPODCTL, "pod", "delete", pod_id], check=False)
            raise RuntimeError("\n".join(tail[-25:]))
        time.sleep(20)

    if finished_state is None:
        print(f"[WINDOW_END] Still running cleanly after {args.max_wait_s}s window; re-invoke attach script to continue polling.", flush=True)
        sys.exit(2)

    # Pull outputs & SHA-256 verify BEFORE teardown, with guaranteed teardown in finally
    worker_summary: dict[str, Any] = {}
    local_sha = ""
    sha_match = False
    try:
        SCRATCH_STAGING.mkdir(parents=True, exist_ok=True)
        tmp_sum = SCRATCH_STAGING / "pod_worker_summary.json"
        http_download(base_url + "/download/summary", tmp_sum)
        worker_summary = json.loads(tmp_sum.read_text(encoding="utf-8"))

        tmp_csv = SCRATCH_STAGING / "pod_study3b_raw.csv"
        nbytes = http_download(base_url + "/download/csv", tmp_csv)
        local_sha = sha256_file(tmp_csv)
        sha_match = local_sha == worker_summary.get("csv_sha256", "")
        print(f"[DOWNLOAD] Pulled {nbytes/1e6:.2f} MB | local_sha={local_sha[:16]}... | match={sha_match}", flush=True)
        assert sha_match, f"SHA mismatch! local={local_sha} pod={worker_summary.get('csv_sha256')}"

        LOCAL_CSV.write_bytes(tmp_csv.read_bytes())
        print(f"[SAVED] Verified CSV -> {LOCAL_CSV}", flush=True)
    finally:
        terminated_utc = utc_now()
        print("[TEARDOWN] Deleting Runpod pod immediately...", flush=True)
        dres = subprocess.run([RUNPODCTL, "pod", "delete", pod_id], capture_output=True, text=True, check=False)
        print(f"[TEARDOWN] delete rc={dres.returncode}", flush=True)
        time.sleep(3)
        after = json.loads(subprocess.run([RUNPODCTL, "pod", "list"], capture_output=True, text=True, check=False).stdout.strip() or "[]")
        if after:
            subprocess.run([RUNPODCTL, "pod", "delete", pod_id], capture_output=True, text=True, check=False)
            time.sleep(3)
            after = json.loads(subprocess.run([RUNPODCTL, "pod", "list"], capture_output=True, text=True, check=False).stdout.strip() or "[]")
        print(f"[TEARDOWN] runpodctl pod list after delete: {len(after)} pod(s) remaining", flush=True)

        wall_total_s = round(time.time() - t_created, 1)
        est_cost = round(wall_total_s / 3600.0 * USD_PER_HR, 4)
        run_state = {
            "run_id": "study3b_real_patient_cellgemma_runpod",
            "label": "EXPLORATORY Study #3B (4-Modality Real-Human-ATC-Patient CellGemma)",
            "approved": "Raidh Shaaz Waleed, 4 Dec 2026: explicit approval up to $1.50 on Runpod ('alll')",
            "grid": "13 primary human ATC patients (8 GSE193581 + 5 External MD Anderson GSE148673, raw single-cell UMI pseudobulks at exact Table M.4 library depths, ZERO bulk shift) x 22 full-scope perturbations (8 single drugs + 2 drug combos + 6 single CRISPRi + 1 dual CRISPRi + 2 single CRISPRa + 1 dual CRISPRa + 2 cytokines) x 2 stochastic replicates = 572 generations",
            "settings": {
                "model": "google/cellgemma-e4b",
                "revision": "6212145e0131d3744171739ea5232afc6aaa7c76",
                "do_sample": True,
                "temperature": 0.7,
                "top_k": 64,
                "top_p": 0.95,
                "max_new_tokens": 1024,
                "base_seed": 20261207,
                "dtype": "bf16 native",
                "batch_sizes": {"short": 48, "medium": 32, "long": 24},
                "libs": worker_summary.get("libs", ""),
            },
            "pod": {
                "pod_id": "[redacted]",
                "gpu": worker_summary.get("gpu", "NVIDIA A100-SXM4-80GB"),
                "cloud": "SECURE",
                "image": "runpod/pytorch:1.0.2-cu1281-torch280-ubuntu2404",
                "min_cuda_version": "12.8",
                "container_disk_gb": 50,
                "usd_per_h": USD_PER_HR,
                "created_utc": created_iso,
                "terminated_utc": terminated_utc,
                "wall_total_s": wall_total_s,
                "load_s": worker_summary.get("load_s"),
                "gen_wall_s": worker_summary.get("gen_wall_s"),
                "n_gpu_calls": worker_summary.get("n_gpu_calls"),
                "all_finite_ok": worker_summary.get("all_finite_ok"),
                "peak_mem_gb_range": worker_summary.get("peak_mem_gb_range"),
            },
            "pod_vs_local_sha256_match": sha_match,
            "csv_sha256": local_sha,
            "rows_written": worker_summary.get("rows_written"),
            "rows_expected": worker_summary.get("rows_expected"),
            "list_pods_after": "empty" if len(after) == 0 else f"NON_EMPTY ({len(after)})",
            "cost": {
                "approved_cap_usd": APPROVED_CAP_USD,
                "est_gpu_cost_from_wall_usd": est_cost,
                "note": "Initial launch attempt stayed initializing/awaiting_container for 189.9s (not running; deleted cleanly) and a 85s $0.06/hr CPU smoke test cost ~$0.0014; actual GPU run cost estimated from exact A100 pod wall time at $2.19/hr.",
            },
        }
        LOCAL_STATE.write_text(json.dumps(run_state, indent=2), encoding="utf-8")
        print(f"[STATE] Wrote redacted {LOCAL_STATE} | wall={wall_total_s}s | est_cost=${est_cost:.4f} (cap ${APPROVED_CAP_USD:.2f})", flush=True)


if __name__ == "__main__":
    main()
