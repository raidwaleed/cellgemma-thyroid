#!/usr/bin/env python3
"""
EXPLORATORY STUDY #3B — RUNPOD ORCHESTRATOR (1x NVIDIA A100-SXM4-80GB).

Safety & Budget Guarantees:
  - Verifies 0 running pods before launch
  - Hard approved budget cap: $1.50 (expected wall time ~18-22 min = ~$0.68-$0.80)
  - Fresh 256-bit random JOB_TOKEN per run (never printed, never logged, never committed)
  - Guaranteed try/finally pod deletion + post-delete `runpodctl pod list` empty check
  - Byte-for-byte local vs pod SHA-256 verification before pod teardown
  - Writes redacted run_state.json (pod_id="[redacted]")
"""

from __future__ import annotations

import base64
import datetime
import hashlib
import json
import secrets
import subprocess
import sys
import time
import urllib.error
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
BUNDLE_TGZ = SCRATCH_STAGING / "study3b_upload_bundle.tar.gz"
MANIFEST_JSON = OUT_DIR / "EXPLORATORY_study3b_grid_manifest.json"
LOCAL_CSV = OUT_DIR / "EXPLORATORY_study3b_cellgemma_raw_outputs.csv"
LOCAL_STATE = OUT_DIR / "run_state.json"

RUNPODCTL = "/go/bin/runpodctl"
GPU_ID = "NVIDIA A100-SXM4-80GB"
IMAGE = "runpod/pytorch:1.0.2-cu1281-torch280-ubuntu2404"
USD_PER_HR = 2.19
APPROVED_CAP_USD = 1.50
MAX_ORCH_WALL_S = 35 * 60  # Hard safety timeout (~$1.28 max)

# Minimal, stdlib-only HTTP runner server started inside the pod on 0.0.0.0:8000.
# Every endpoint requires the exact 256-bit JOB_TOKEN in the URL path.
POD_SERVER_PY = r'''
import hashlib, http.server, json, os, pathlib, socketserver, subprocess, tarfile

TOKEN = os.environ["JOB_TOKEN"]
WORK = pathlib.Path("/workspace/study3b_job")
WORK.mkdir(parents=True, exist_ok=True)
PREFIX = "/" + TOKEN

class H(http.server.BaseHTTPRequestHandler):
    def log_message(self, fmt, *args):
        pass

    def _send_json(self, code, obj):
        b = json.dumps(obj).encode()
        self.send_response(code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(b)))
        self.end_headers()
        self.wfile.write(b)

    def _send_file(self, path):
        if not path.exists():
            self._send_json(404, {"error": "not_found"})
            return
        sz = path.stat().st_size
        self.send_response(200)
        self.send_header("Content-Type", "application/octet-stream")
        self.send_header("Content-Length", str(sz))
        self.end_headers()
        with open(path, "rb") as f:
            while True:
                chunk = f.read(1 << 18)
                if not chunk:
                    break
                self.wfile.write(chunk)

    def do_GET(self):
        if not self.path.startswith(PREFIX + "/"):
            self._send_json(403, {"error": "forbidden"})
            return
        ep = self.path[len(PREFIX):]
        if ep == "/health":
            self._send_json(200, {"ok": True})
        elif ep == "/status":
            st = {}
            sp = WORK / "status.json"
            if sp.exists():
                try:
                    st = json.loads(sp.read_text())
                except Exception as e:
                    st = {"parse_error": str(e)}
            tail = []
            lp = WORK / "worker.log"
            if lp.exists():
                lines = lp.read_text(errors="replace").splitlines()
                tail = lines[-25:]
            self._send_json(200, {"status": st, "log_tail": tail})
        elif ep == "/download/csv":
            self._send_file(WORK / "study3b_cellgemma_raw_outputs.csv")
        elif ep == "/download/summary":
            self._send_file(WORK / "study3b_worker_summary.json")
        else:
            self._send_json(404, {"error": "unknown_endpoint"})

    def do_POST(self):
        if self.path != PREFIX + "/upload":
            self._send_json(403, {"error": "forbidden"})
            return
        n = int(self.headers.get("Content-Length", "0"))
        exp_sha = self.headers.get("X-Expected-Sha256", "").strip()
        raw = self.rfile.read(n)
        got_sha = hashlib.sha256(raw).hexdigest()
        if exp_sha and got_sha != exp_sha:
            self._send_json(400, {"error": "sha_mismatch", "got": got_sha})
            return
        tgz = WORK / "bundle.tar.gz"
        tgz.write_bytes(raw)
        with tarfile.open(tgz, "r:gz") as tf:
            tf.extractall(WORK)
        logf = open(WORK / "worker.log", "wb")
        env = os.environ.copy()
        env["STUDY3B_WORK"] = str(WORK)
        p = subprocess.Popen(["python3", "-u", str(WORK / "study3b_runpod_worker.py")], stdout=logf, stderr=subprocess.STDOUT, env=env)
        self._send_json(200, {"started": True, "pid": p.pid, "bundle_sha256": got_sha})

class S(socketserver.ThreadingMixIn, http.server.HTTPServer):
    daemon_threads = True
    allow_reuse_address = True

print("STUDY3B_HTTP_READY", flush=True)
S(("0.0.0.0", 8000), H).serve_forever()
'''


def utc_now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def run_cmd(cmd: list[str], check: bool = True) -> subprocess.CompletedProcess[str]:
    return subprocess.run(cmd, capture_output=True, text=True, check=check)


def http_json(url: str, method: str = "GET", data: bytes | None = None, headers: dict[str, str] | None = None, timeout: int = 30) -> tuple[int, Any]:
    hdrs = {"User-Agent": "curl/8.5.0"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, data=data, method=method, headers=hdrs)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, json.loads(r.read().decode("utf-8"))
    except urllib.error.HTTPError as e:
        body = e.read().decode("utf-8", errors="replace")
        return e.code, body


def http_download(url: str, dst: Path, timeout: int = 90) -> int:
    req = urllib.request.Request(url, method="GET", headers={"User-Agent": "curl/8.5.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r, open(dst, "wb") as f:
        total = 0
        while True:
            chunk = r.read(1 << 18)
            if not chunk:
                break
            f.write(chunk)
            total += len(chunk)
    return total


def main() -> None:
    assert BUNDLE_TGZ.exists(), f"Missing {BUNDLE_TGZ} — run EXPLORATORY_study3b_build_inputs.py first"
    manifest = json.loads(MANIFEST_JSON.read_text(encoding="utf-8"))
    bundle_sha = sha256_file(BUNDLE_TGZ)
    assert bundle_sha == manifest["artifacts"]["bundle_tgz_sha256"]

    # 1. Verify zero running pods
    lst = json.loads(run_cmd([RUNPODCTL, "pod", "list"]).stdout.strip() or "[]")
    assert len(lst) == 0, f"Refusing to launch while {len(lst)} pod(s) already running!"
    print("[PRECHECK] Verified 0 running Runpod pods.", flush=True)

    token = secrets.token_hex(32)  # 256-bit secret, never printed or saved
    srv_b64 = base64.b64encode(POD_SERVER_PY.encode("utf-8")).decode("ascii")
    env_json = json.dumps({"JOB_TOKEN": token, "SRV_B64": srv_b64})
    # Zero single quotes / zero $ expansion: works identically under shlex.split or bash -c
    docker_args = (
        'python3 -u -c "import os,base64;'
        'exec(base64.b64decode(os.environ.get('
        'chr(83)+chr(82)+chr(86)+chr(95)+chr(66)+chr(54)+chr(52)'
        ')).decode())"'
    )

    pod_id: str | None = None
    created_utc = utc_now()
    t_pod_create = time.time()
    worker_summary: dict[str, Any] = {}
    local_sha = ""
    sha_match = False

    try:
        print(f"[LAUNCH] Creating 1x {GPU_ID} Secure Cloud pod ({IMAGE})...", flush=True)
        create_cmd = [
            RUNPODCTL, "pod", "create",
            "--name", "cellgemma-study3b-atc13",
            "--gpu-id", GPU_ID,
            "--gpu-count", "1",
            "--cloud-type", "SECURE",
            "--image", IMAGE,
            "--container-disk-in-gb", "50",
            "--min-cuda-version", "12.8",
            "--ports", "8000/http",
            "--ssh=false",
            "--env", env_json,
            "--docker-args", docker_args,
        ]
        res = run_cmd(create_cmd)
        pod_info = json.loads(res.stdout)
        pod_id = pod_info["id"]
        created_utc = utc_now()
        t_pod_create = time.time()
        print("[LAUNCH] Pod created. Waiting for runtimeStatus=='running' (image pull + start)...", flush=True)

        # 2a. Wait for container runtimeStatus == 'running' (up to 6 min for cold 10GB PyTorch pull)
        running_ok = False
        for attempt in range(72):
            pg = run_cmd([RUNPODCTL, "pod", "get", pod_id], check=False)
            if pg.returncode == 0 and pg.stdout.strip():
                pinfo = json.loads(pg.stdout)
                rs = pinfo.get("runtimeStatus")
                rr = pinfo.get("runtimeStatusReason")
                if attempt % 6 == 0 or rs == "running":
                    print(f"[BOOT {attempt*5}s] runtimeStatus={rs} ({rr})", flush=True)
                if rs == "running":
                    running_ok = True
                    break
                if rs in ("error", "terminated"):
                    raise RuntimeError(f"Pod entered terminal state: {rs} ({rr})")
            time.sleep(5)
        if not running_ok:
            raise RuntimeError("Pod container did not reach runtimeStatus=='running' within 360s")

        base_url = f"https://{pod_id}-8000.proxy.runpod.net/{token}"

        # 2b. Poll /health up to 120s
        healthy = False
        last_err = ""
        for attempt in range(24):
            try:
                code, body = http_json(base_url + "/health", timeout=10)
                if code == 200 and isinstance(body, dict) and body.get("ok"):
                    healthy = True
                    print(f"[HEALTH] Pod HTTPS proxy ready after {attempt*5}s (total boot {time.time()-t_pod_create:.1f}s).", flush=True)
                    break
                last_err = f"HTTP {code}: {str(body)[:120]}"
            except Exception as e:
                last_err = str(e)[:120]
            if attempt % 4 == 0:
                print(f"[HEALTH wait {attempt*5}s] {last_err}", flush=True)
            time.sleep(5)
        if not healthy:
            raise RuntimeError(f"Pod HTTPS proxy never became healthy. Last error: {last_err}")

        # 3. Upload bundle and start GPU worker
        bundle_bytes = BUNDLE_TGZ.read_bytes()
        code, up_resp = http_json(
            base_url + "/upload",
            method="POST",
            data=bundle_bytes,
            headers={"Content-Type": "application/octet-stream", "X-Expected-Sha256": bundle_sha},
            timeout=60,
        )
        assert code == 200 and isinstance(up_resp, dict) and up_resp.get("started"), f"Upload failed: {code} {up_resp}"
        print(f"[UPLOAD] Uploaded {len(bundle_bytes)/1e6:.2f} MB (sha256 verified) -> worker PID {up_resp['pid']} started.", flush=True)

        # 4. Poll /status every 20s until DONE / TIME_STOPPED / hard wall guard
        last_line = ""
        while True:
            wall = time.time() - t_pod_create
            if wall > MAX_ORCH_WALL_S:
                raise RuntimeError(f"Orchestrator hard wall guard reached ({wall:.0f}s)")
            time.sleep(20)
            try:
                code, st_resp = http_json(base_url + "/status", timeout=20)
            except Exception as e:
                print(f"[POLL {wall/60:.1f}m] transient HTTP error: {e}", flush=True)
                continue
            if code != 200 or not isinstance(st_resp, dict):
                print(f"[POLL {wall/60:.1f}m] HTTP {code}", flush=True)
                continue
            st = st_resp.get("status", {})
            tail = st_resp.get("log_tail", [])
            state = st.get("state", "STARTING")
            newest = tail[-1] if tail else ""
            if newest != last_line:
                print(f"[POLL {wall/60:.1f}m | {state}] {newest}", flush=True)
                last_line = newest
            else:
                print(f"[POLL {wall/60:.1f}m | {state}] done={st.get('done', 0)}/{st.get('total', '?')} peak={st.get('peak_mem_gb', '?')}GB", flush=True)
            if state in ("DONE", "TIME_STOPPED"):
                break
            # Check for uncaught Python traceback in worker log
            if any("Traceback (most recent call last):" in ln for ln in tail) and state not in ("DONE", "TIME_STOPPED"):
                raise RuntimeError("Worker crashed:\n" + "\n".join(tail[-20:]))

        # 5. Pull worker summary & raw CSV over HTTPS, verify SHA-256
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
        # 6. ALWAYS delete pod immediately & verify 0 pods remain!
        terminated_utc = utc_now()
        if pod_id is not None:
            print("[TEARDOWN] Deleting Runpod pod immediately...", flush=True)
            del_res = run_cmd([RUNPODCTL, "pod", "delete", pod_id], check=False)
            print(f"[TEARDOWN] delete rc={del_res.returncode}", flush=True)
            time.sleep(3)
            after = json.loads(run_cmd([RUNPODCTL, "pod", "list"], check=False).stdout.strip() or "[]")
            print(f"[TEARDOWN] runpodctl pod list after delete: {len(after)} pod(s) remaining", flush=True)
            if after:
                # Retry delete once if still terminating
                run_cmd([RUNPODCTL, "pod", "delete", pod_id], check=False)
                time.sleep(3)
                after = json.loads(run_cmd([RUNPODCTL, "pod", "list"], check=False).stdout.strip() or "[]")
            wall_total_s = round(time.time() - t_pod_create, 1)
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
                    "gpu": worker_summary.get("gpu", GPU_ID),
                    "cloud": "SECURE",
                    "image": IMAGE,
                    "min_cuda_version": "12.8",
                    "container_disk_gb": 50,
                    "usd_per_h": USD_PER_HR,
                    "created_utc": created_utc,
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
                },
            }
            LOCAL_STATE.write_text(json.dumps(run_state, indent=2), encoding="utf-8")
            print(f"[STATE] Wrote redacted {LOCAL_STATE} | wall={wall_total_s}s | est_cost=${est_cost:.4f} (cap ${APPROVED_CAP_USD:.2f})", flush=True)


if __name__ == "__main__":
    main()
