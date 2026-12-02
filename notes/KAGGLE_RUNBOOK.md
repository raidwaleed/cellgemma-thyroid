# Kaggle runbook (primary route): CellGemma on 2xT4, bf16 — click path for Raidh
Written 2 Dec 2026 (Asia/Makassar); **v3 after Kaggle run 2: bf16 across both T4s works** (fp16 overflow and the 4-bit lm_head crash are in  and ) (see `notes/FP16_DIAGNOSIS.md`). Files needed on your computer: `notebooks/cellgemma_kaggle_bf16.ipynb` (the old `cellgemma_kaggle_fp16.ipynb` is superseded: do not use it) and (optional) `run_bundle.zip`.
UI labels were cross-checked against three third-party Kaggle guides (github.com/TejasNaik24/Kleos-Models docs/kaggle.md; github.com/tudelft/AE4353-Y26 kaggle.md; huggingface.co/ihemanthc/tollgate-router notebooks/README.md), **not** by opening your Kaggle account; Kaggle's layout can differ slightly. Nothing here spends money.

## 0a. Fresh session required (after Kaggle run 3)
Run 3 failed because a leaked ~7.4 GiB from a failed load made the retry OOM. **Always start a new session** (or Run > Restart session / Restart & clear all outputs) before Run All. Do not re-run the load cell in a session that already failed a load. If the load cell says "Restart session", do that and Run All; do not retry in place.

## 0. Optional, recommended BEFORE the Kaggle run: 3 clicks on the official Space (no account needed as far as I know; I have not opened it)
Follow `fidelity/README_FIDELITY.md`: on huggingface.co/spaces/google/cellgemma click the presets **Trametinib**, **Dasatinib** (A549) and **Mute MYC** (K562) with the defaults (180 tokens, temperature 0); check the "(N tokens)" it shows equals 4,156 / 4,137 / 4,484; save each generated gene sequence (with + / - signs, in order) to `fidelity/space_outputs/<id>.txt`, and paste the same texts into the notebook's `SPACE_TEXTS` parameter. If you skip this, the notebook still runs and saves its own greedy outputs; you can compare later.

## A. Pilot (about 25-60 min of GPU quota [estimate; the 48 s figure is a short reference run, not the pilot])
1. *(Optional, one time)* kaggle.com > **+ Create > New Dataset** > drag in `run_bundle.zip` > title e.g. `cellgemma-thyroid-bundle` > keep **Private** > **Create**. Skip this if you want: the notebook has the same files embedded and uses them when no dataset is attached.
2. kaggle.com > **+ Create > New Notebook**.
3. In the notebook: **File > Import Notebook** > choose `cellgemma_kaggle_bf16.ipynb`.
4. Right panel > **Session options** (or Settings):
   - **Accelerator: GPU T4 x2**
   - **Internet: On** (works because your phone is verified; needed for pip and the ~16 GB model download from Hugging Face; no HF token or login needed).
5. *(If you did step 1)* right panel > **Input > + Add Input > Datasets** > your dataset > **+**. The mount path varies by account; the notebook searches for it, you do not need to copy it.
6. **Run > Run All**. It runs: install -> GPU check -> inputs + hash check -> load **bf16** on both T4s (explicit device_map, 13 GiB cap each) -> **layer-by-layer preflight** -> selftest -> **pilot (10 conditions x 3 repeats + 2 DMSO controls)** -> diagnostics. `RUN_MAIN` is False, so it stops after the diagnostics.
   - If a cell says *"Need 2 GPUs"*: Accelerator is not T4 x2. If it says *"Run > Restart session"*: do that and Run All again (the install is kept).
   - **Expected lines (v4, after the run-3 load fix):** GPU check says `bf16: native=False` (and does **not** say the GPU has native bf16, even if `is_bf16_supported()` is True). The load cell should print `trying device_map='auto' with max_memory=...` first (no ValueError about `per_layer_model_projection`). Then a device split across **both** cards (not `cuda:1 0.0 GiB`), with each around 7-8 GiB allocated after load. Preflight: `[bf16-2gpu] ... final logits finite: True`, no `FIRST NON-FINITE`, then `preflight PASSED for PRECISION=bf16-2gpu`. Selftest prints `SELFTEST OK`. Then the pilot and a diagnostics/VERDICT block. **Copy the preflight, selftest and VERDICT block back to me.** `RUN_MAIN` stays False.
   - Hash check line must read `OK (15 files)`; any `MISMATCH` means stop and tell me.
7. Read the last cell output: lines tagged `[PASS] / [WARN] / [FAIL]`, `s/condition`, tok/s, ETA table, and `VERDICT`. **Copy that whole block back to me**, then download `cellgemma_raw_outputs.csv` (right panel > Output / file browser > `/kaggle/working`) before stopping the session.
8. **Stop the session** (power icon / Session options > Stop) so it does not keep using GPU quota.

## B. Main run, tier A only (approved 2 Dec 2026, 9:52 PM WITA — free Kaggle, no spend)

Use the **new** notebook `notebooks/cellgemma_kaggle_main_tierA.ipynb` (leave `notebooks/cellgemma_kaggle_bf16.ipynb` as the untouched pilot copy). sha256 is in `notes/cellgemma_kaggle_main_tierA.sha256`.

**Config already set in that file (do not change the frozen PREREGISTRATION block):** `RUN_MAIN = True`, `REPEATS = 3`, `MAIN_MAX_RUN_ORDER = 50`, `MAIN_INCLUDE_DMSO = True`, `PRECISION = "bf16-2gpu"`, `MAX_TOTAL_MINUTES = 660`. Grid size: **650** drug conditions (50 drugs × 13 lines) **+ 13 DMSO = 663** conditions. At the pilot-measured **344 s/condition**, that is **63.4 GPU-h** (62.1 h without the DMSO controls). Free Kaggle = 30 GPU-h/week ≈ **three weeks** of quota (about two 11 h sessions plus a shorter one each week). First session also spends time on install, ~16 GB model download, preflight and selftest, so generate time is a bit less than 11 h.

### B1. Upload into the existing Kaggle notebook
1. Open https://www.kaggle.com/code/raidhshaazwaleed/notebookd55d8525a4/edit (account **raidhshaazwaleed**). If a session is running, **Stop** it first. Use **Run > Restart session** (or Restart & clear all outputs) so you are not continuing a leaked-load session.
2. **File > Import Notebook** > upload `notebooks/cellgemma_kaggle_main_tierA.ipynb` from the computer (this replaces the editor contents of this same notebook; the old pilot version remains in **Versions**). Confirm the first **Parameters** cell shows `RUN_MAIN = True`, `REPEATS = 3`, `MAIN_MAX_RUN_ORDER = 50`, and `KAGGLE_QUOTA_HOURS_ALREADY_USED = 0` (or the hours already used this week, if any).
3. Right panel > **Session options**: **Accelerator: GPU T4 x2**, **Internet: On**.
4. *(Optional, first main session)* Input > **+ Add Input > Your Work / Notebook Output** > the **pilot** version that contains `cellgemma_raw_outputs.csv` > **+**. That skips the 12 already-finished pilot conditions (~69 min). Attach only one previous output at a time.
5. **Save Version > Save & Run All (Commit)** (top right). This runs in the background; closing the browser is fine. An interactive **Run All** is not safe for an 11 h job (it ends when the browser closes).
6. Watch **Versions** > the running version > **Logs**. Hash check must read `OK (15 files)`. Preflight must say `preflight PASSED for PRECISION=bf16-2gpu`. Selftest must say `SELFTEST OK`. Then you should see `[main] … to run` and per-condition lines at ~344 s.
7. The notebook **stops itself** when the 11 h session guard or the weekly 30 h quota guard is close (it will not start a new condition with < 8 min left). That is a normal finish; Output is kept. After it stops, open the version > **Output** and download `/kaggle/working/cellgemma_raw_outputs.csv` and `run_state.json`. Optionally also **+ Create > New Dataset** (private) and upload those two files as a backup.
8. **Stop** any leftover interactive session (power icon / Session options > Stop) so it does not keep using quota. Record how many GPU hours Kaggle shows as used this week.

### B2. Resume in later sessions (same notebook)
1. Re-open the same edit URL. Restart / start a clean session (T4 x2, Internet On).
2. Expand **Parameters** and set `KAGGLE_QUOTA_HOURS_ALREADY_USED` to the **GPU hours already used this week** (for example 11 after one full session, ~22 after two). Leave `RUN_MAIN`, `REPEATS`, and `MAIN_MAX_RUN_ORDER` as they are. If the weekly quota is already exhausted, do not start a GPU session; wait until the account's weekly quota resets, then set this value to the new week's used amount (usually 0).
3. Input > **+ Add Input > Your Work / Notebook Output** > attach **only the latest version that has the CSV** (the most recent successful or time-guard stop). If a version failed without Output, attach the last one that does have the CSV. Finished conditions are merged and skipped.
4. **Save Version > Save & Run All (Commit)** again. Repeat until the logs show `[main] … 0 to run` (or `conditions requested, N already complete, 0 to run`) and the CSV has 663 × 3 = **1,989** generation rows (or 1,953 if DMSO were disabled — it is enabled).
5. Download the final CSV (and keep every session's Output as a backup). Scoring stays `scripts/score_cellgemma_outputs.py` after the batch, as pre-registered.

The stale 8–14 h / 45–75 s/condition figures in earlier drafts are **wrong** for this model; use **344 s/condition** from the reviewed pilot.

## C. Afterwards
Send me (or place on the box) `cellgemma_raw_outputs.csv`; scoring is `scripts/score_cellgemma_outputs.py` exactly as pre-registered. Each row records `mode` (fp16fix-2gpu / bf16-2gpu / 4bit-nf4-bf16 / 4bit-nf4-fp16fix: rows from different precisions are never silently mixed; analyse them separately), library versions, finite flag, tok/s, peak memory, so mixed runs stay distinguishable.

## D. Fallback: Colab free T4, 4-bit (only if Kaggle fails)
`notebooks/cellgemma_colab_4bit.ipynb`: colab.research.google.com > File > Upload notebook > Runtime > Change runtime type > **T4 GPU** > Save > Runtime > Run all; allow Google Drive access (checkpoints go to `My Drive/cellgemma_thyroid`). Same pilot + diagnostics; rows are tagged `4bit-nf4-bfloat16` (**do not change `COMPUTE_DTYPE` to float16: it overflows for this model**).
