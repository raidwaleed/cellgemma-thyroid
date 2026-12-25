# EXPLORATORY thyroid reality check, Round 2: log of the model-generation attempts

**EXPLORATORY.** This is an operational log, not part of the lock and not an analysis. It records every attempt to produce the 39 new
CellGemma generations (protocol section 7), so that nothing is hidden. No locked file was changed by any attempt. Times are UTC, with WITA
(UTC+8) in brackets. The pod ID and the transfer token are deliberately not recorded (same convention as the earlier Runpod runs).

## Attempt 1 (25 December 2026): FAILED before generating anything, host GPU fault

**Approval.** Raidh, "Approve spend", about 12:17 WITA: one Runpod A100 80GB pod, at most 40 minutes, ceiling $1.50 in total. The quote in
the chat was community $1.39/h or secure $2.19/h.

**Pod.** 1 x NVIDIA A100-SXM4-80GB, COMMUNITY cloud, $1.39/h, 50 GB container disk, image `runpod/pytorch:1.0.2-cu1281-torch280-ubuntu2404`,
host CUDA 13.2, driver 595.112.13, automatic stop set 40 minutes after creation. Created 04:22:45 (12:22:45 WITA). Deleted by me with
`delete-pod` at about 04:47 (12:47 WITA); `list-pods` afterwards was empty. About 24 minutes in total.

**What worked.**
- File upload over the pod's private web port: 9 of 9 files, HTTP 201, sizes as expected.
- sha256 of the 5 locked files on the pod equals the lock (5 of 5 OK): `cellgemma_core.py`, `run_bundle.zip`,
  `EXPLORATORY_run_round2_runpod.py`, `new_run_conditions.tsv`, `new_drug_smiles.tsv`.
- Set-up: transformers 5.25.0, torch 2.8.0+cu128, pandas 3.1.2; weights download 74 s, hash check 12 s, all weight hashes OK (`attempt1_logs/setup.log`).
- The runner's `--plan` check on the pod printed the same 13 prompt hashes as the local check, and the 3 bridging prompts are identical to the original
  runs' prompts (`attempt1_logs/plan_on_pod.log`).

**What failed.** CUDA could not start: `torch.cuda.is_available()` returned False with "Error 802: system not yet initialized". `nvidia-smi`
could see the GPU (A100-SXM4-80GB, 81920 MiB) and `/dev/nvidia4` existed, but the GPU's "Fabric GUID" showed N/A. My reading is that the host's
NVSwitch/fabric manager was not started (common for SXM boards); I could not verify that and cannot fix it from inside a container. The runner crashed
while loading the model at 04:40:57 (12:40:57 WITA), and a second CUDA test at 04:46 (12:46 WITA) failed the same way (`attempt1_logs/run.log`).

**Output.** 0 generations. No CellGemma output exists from this attempt, so nothing was kept or discarded. No measured expression value was opened.

**Lost time.** About 10 minutes passed between the file upload (04:24) and the start of set-up (04:34), because this session's worker process was
restarted. The pod sat idle (billed) in that gap. The idle gap did not cause the failure, but it did add cost.

**Cost.** Account balance $7.7761 before and $7.2838 right after deleting the pod, so $0.49 measured from the balance. My arithmetic
(24.5 minutes at $1.39/h) gives about $0.57, so the balance may settle a little later. Budget left under the $1.50 ceiling: about $0.93 to $1.01.

**Lessons for the next attempt (operational only; the protocol is unchanged).**
1. Run a 5-second CUDA test as the very first command on a new pod, before uploading or installing anything. If it fails, delete the pod at once.
2. Do the steps in as few calls as possible: start the upload server and test CUDA, upload all files, then one detached script that checks hashes,
   sets up, re-checks the prompts and generates.
3. Prefer the secure cloud A100 SXM ($2.19/h): the two earlier successful runs (2 December) used it, and the community pool just gave a bad host.
