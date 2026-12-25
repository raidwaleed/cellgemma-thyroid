# EXPLORATORY thyroid reality check, Round 2: log of the model-generation attempts

**EXPLORATORY.** This is an operational log, not part of the lock and not an analysis. It records every attempt to produce the 39 new
CellGemma generations (protocol section 7), so that nothing is hidden. No locked file was changed by any attempt. Times are UTC, with WITA
(UTC+8) in brackets. The pod IDs and the transfer tokens are deliberately not recorded (same convention as the earlier Runpod runs).

## Status after two attempts (25 December 2026, about 13:25 WITA)

| Attempt | Pod | Result | Generations kept | Cost (arithmetic) |
|---|---|---|---|---|
| 1 | community A100 SXM, $1.39/h, about 24.5 min | host GPU could not start CUDA (error 802) | 0 | about $0.57 |
| 2 | secure A100 SXM, $2.19/h, 19.8 min | automatic stop erased the container disk before the outputs were pulled | 0 | about $0.72 |

Total spent: $7.7761 to $6.4659 on the account balance = **$1.31**, no model output retrieved. Both pods are deleted (`list-pods` empty; the balance did not
change in a reading taken after the last deletion). Of the $1.50 ceiling Raidh approved on 25 December about 12:17 WITA, about $0.19 is left.
No CellGemma output exists for the 13 new conditions, so Round 2 cannot go on to the G-gen check, the data download or the analysis.

## Attempt 1: FAILED before generating anything (host GPU fault)

**Approval.** Raidh, "Approve spend", about 12:17 WITA: one Runpod A100 80GB pod, at most 40 minutes, ceiling $1.50 in total. The quote in
the chat was community $1.39/h or secure $2.19/h.

**Pod.** 1 x NVIDIA A100-SXM4-80GB, COMMUNITY cloud, $1.39/h, 50 GB container disk, image `runpod/pytorch:1.0.2-cu1281-torch280-ubuntu2404`,
host CUDA 13.2, driver 595.112.13, automatic stop set 40 minutes after creation. Created 04:22:45 (12:22:45 WITA). Deleted by me with
`delete-pod` at about 04:47 (12:47 WITA); `list-pods` afterwards was empty. About 24.5 minutes in total.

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
restarted. The pod sat idle (billed) in that gap. It did not cause the failure, but it added cost.

**Cost.** The balance read $7.7761 before and $7.2838 right after deleting the pod, so $0.49 at that moment. That was too early: the arithmetic
(24.5 minutes at $1.39/h) gives about $0.57, and the later total for both attempts ($1.31) fits $0.57 plus about $0.74 for attempt 2. The balance lags by a few cents.

## Attempt 2: FAILED, outputs lost when the automatic stop erased the container disk

**Approval.** Raidh, "Approve retry", shortly before 12:55 WITA: one new pod on the secure cloud at $2.19/h, at most 20 minutes (at most $0.73), delete it at
once if its GPU fails a 5-second CUDA test.

**Pod.** 1 x NVIDIA A100-SXM4-80GB, SECURE cloud, $2.19/h, 50 GB container disk, no volume, same image. Created 04:55:02 (12:55:02 WITA). Automatic stop
set for 05:14:51 (13:14:51 WITA), 19.8 minutes after creation. Found stopped (EXITED) at about 05:21 (13:21 WITA) and deleted by me straight after.

**What worked.**
- The CUDA gate passed at 05:06:58 (13:06:58 WITA): `torch.cuda.is_available()` True and a test matrix multiply correct, same driver 595.112.13.
- 10 of 10 files uploaded, HTTP 201. The chain script started at 05:09:31 (13:09:31 WITA). Its first step passed; the last output I saw (at 05:09:34) was
  `CHAIN_BEGIN 2026-12-25T05:09:31Z` followed by `cellgemma_core.py: OK`, `run_bundle.zip: OK`, `EXPLORATORY_run_round2_runpod.py: OK`,
  `new_run_conditions.tsv: OK`, `new_drug_smiles.tsv: OK`, i.e. the 5 locked files on the pod equal the lock.

**What went wrong.**
1. This session's worker process restarted twice around this attempt. The first gap was between creating the pod (04:55:02) and my first command (05:06:58):
   about 12 minutes of idle billing. The second was after the chain started (05:09:34): I was away until about 05:21.
2. My design flaw: I set the automatic stop as the cost cap but left the outputs on the pod's container disk. Runpod clears the container disk when a pod
   stops (docs.runpod.io/pods/storage/types), and I had assumed a stop keeps the disk. At 05:14:51 the pod stopped and everything in `/root/st` was erased,
   including the model outputs if the run had finished by then.
3. I did not see the run's progress after 05:09:34, so I do not know whether set-up, the prompt re-check or the generation had finished before the stop.
   Nothing can be recovered: starting a stopped pod gives a fresh container disk.

**Output.** None retrieved: 0 generations. No measured expression value was opened. Nothing was kept or discarded.

**Cost.** 04:55:02 to 05:14:51 = 19.8 minutes at $2.19/h = about $0.72. The balance moved from $7.2838 (read right after attempt 1) to $6.4659 = $0.82, which
includes attempt 1's bill settling after I first measured it. A stopped pod's container disk is not billed, and the balance did not move after the deletion.

## Lessons, if a third attempt is ever approved (operational only; the protocol is unchanged)
1. Put the outputs on a persistent volume (`mounts.persistent`, 10 GB minimum, mounted at `/workspace`; Runpod marks it deprecated but it still works) and
   run the runner with `--work` on that volume, so an automatic stop cannot erase them.
2. Start the chain automatically as soon as the last file arrives, so that after creating the pod I need only one command (the upload) from the chain's side.
3. Pull the outputs the moment the chain log shows `RUN_EXIT`, check sha256 on the pod against the local copy, then delete the pod.
4. Set the automatic stop (30 minutes) and the cost ceiling so that they survive one session gap of about 11 minutes.
5. Run a 5-second CUDA test first (this worked in attempt 2), and prefer the secure cloud (the community pool gave a bad host).
6. Read the balance only some minutes after a deletion: it lags by a few cents.
