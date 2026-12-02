# CellGemma thyroid screen on Modal (tier A, 663 conditions)

Built 2 Dec 2026, ~11 PM WITA (Asia/Makassar), **without a Modal token. Nothing has run on Modal yet.** No account, no
deploy, no `modal run`, no money spent. Every speed and cost number below is labelled **MEASURED** or **ESTIMATE**.

## What is here

| File | Purpose |
|---|---|
| `modal_cellgemma.py` | Modal app: weights → Volume, `speedtest`, `run_tier_a` (sharded, cost-guarded), `status`, `gather`; plus a plain-Python CLI (`plan`, `validate`, `merge`, `check-env`) that never calls Modal |
| `cellgemma_core.py` | Modal-free core: bundle hash check, tier-A grid, sharding, checkpoint store, batched left-padded generate, cost model/guard, merge, pilot comparison |
| `tests/test_modal_cpu.py` | 33 CPU tests (no GPU, no network, no Modal) |
| `venv_modal_test/` | local test env (CPU torch 2.15, transformers 5.25.0, modal 1.7.0); rebuildable, not needed on Modal |

**Frozen artifacts are untouched** (verified by the tests): `notebooks/run_cellgemma.py` 82f2072a…, `run_bundle.zip`
1218abd8…, `notes/PREREGISTRATION.md` 5c606fa6…, `drug_panel.csv` 3cc42e84…, pilot notebook e37dffce…, tier-A notebook
e71c6ff3…. Inside every container the app checks the zip sha256, extracts it, checks all **15 files** (13 input JSONs +
`drug_panel.csv` + `run_cellgemma.py`) against the frozen manifest and the bundle's `MANIFEST.sha256`, then imports the
frozen `run_cellgemma.py` for `build_prompt`, `wrap_turn`, `parse_signed`, `load_conditions` (drug panel + run order) and
`preflight_finite`. Frozen generation settings: CONC_UM 5.0, T 0.7, max_new_tokens 1024, SEED 20261202, R = 3, top-k/top-p
from the model's `generation_config.json` (as in the pilot), **native bfloat16 weights and compute, no quantisation, no
emulation** (the loader asserts every parameter is bf16 and that the GPU supports bf16).

Grid: `rc.load_conditions(max_run_order=50, gdsc2_only=False, controls=True)` → 50 drugs + DMSO × 13 lines = **663
conditions × 3 reps = 1,989 generations**, exactly the tier-A notebook's `MAIN_CONDS` (tests compare the notebook's
`MAIN_MAX_RUN_ORDER`, `MAIN_INCLUDE_DMSO`, `MAIN_GDSC2_ONLY`, `REPEATS`, `CONC_UM`, `TEMPERATURE`, `MAX_NEW_TOKENS`, `SEED`).

**Do not run Kaggle tier A and Modal tier A at the same time** for the same analysis: pick one output file to score.

## Model weights

`google/cellgemma-e4b` is **public, not gated** (HF API checked 2 Dec 2026: `gated: false`, `private: false`), so **no HF
token / Modal Secret is needed**. The app pins revision `6212145e0131d3744171739ea5232afc6aaa7c76` (lastModified
2026-12-01 13:21 UTC, i.e. before the Kaggle pilot ran) and downloads only config, generation config, tokenizer, the 3
safetensors shards, `controls_sample.json` and the Tahoe `mean_delta_global.json` (~15.6 GB) once into the Volume
`cellgemma-weights`, with a size + sha256 manifest. Every GPU container reuses it. Optional, only if you hit HF rate
limits: `modal secret create huggingface HF_TOKEN=<token>` and `export CELLGEMMA_HF_SECRET=huggingface` before `modal run`.

## Modal price (verified) and how cost is counted

From https://modal.com/pricing, per-second tab, fetched 2 Dec 2026 (re-check live with `modal billing rates --json`):

| GPU | $/s | $/h | used for |
|---|---:|---:|---|
| H100 SXM5 | 0.001192 | **4.2912** | default (`gpu="H100"`; Modal may upgrade to H200 at the H100 price; `H100!` forbids that, used for the speedtest) |
| B200 | 0.002081 | 7.4916 | option |
| H200 | 0.001386 | 4.9896 | option |
| CPU | 0.0000131 / physical core | | we request 2 cores |
| Memory | 0.00000222 / GiB | | we request 24 GiB |

**The H100 ambiguity is resolved:** the list price is $0.001192/s = $4.29/h. The "$3.95 / GPU-hr" on the same page is
only the illustrative "Why serverless?" example (*"Avg 50 GPUs × 24 hrs × $3.95 / GPU-hr"*), not a rate. Our all-in rate
for one H100 container is **$4.5773/h** (GPU + 2 cores + 24 GiB). Region pinning (1.15–1.75×) and non-preemptible (3×)
are **not** used. Modal bills container start-up/load time and a scale-down idle window (we set `scaledown_window=2`).

Starter plan (same page): $0 + compute, **$30/month included compute**, **10 GPU concurrency**, workspace budget
("If you want to limit your monthly spend, you can set a Workspace budget"). ⚠ Modal's GPU guide says *"Using a GPU
requires having a valid payment method on file"* — so the $30 credit may not unlock GPUs until a card is on the Modal
account (you add it on modal.com yourself; never through me). **Unverified** whether Starter credit alone suffices.

## Batching, padding and why outputs will not be bit-identical to the pilot

* HF `generate` with **left padding + attention mask**; each condition contributes its missing reps as identical rows
  (the same thing `num_return_sequences=R` does). Default **8 conditions × 3 reps = 24 sequences per call**; conditions are
  sorted by prompt length (4,102–4,212 tokens in the pilot) so padding is ≤ ~110 tokens. On an exception (e.g. OOM) the
  batch is split in halves; a single failing condition falls back to one rep at a time (notebook behaviour). vLLM was
  **not** used: Gemma4 support exists upstream, but I could not confirm `google/cellgemma-e4b` (fine-tune loader fix
  PR #54917) offline, so the safe HF path is used.
* **Seeds:** a call with one condition uses the notebook's exact seed formula (crc32 of SEED|line|drug|conc|rep|n). A
  multi-condition call uses a crc32 over all its condition keys; the seed actually used is written to the `seed` column.
  Batch composition depends on which conditions were still missing, so a resumed run is not bit-reproducible — sampling
  at T = 0.7 is stochastic anyway, and the pilot itself (emulated bf16 on 2×T4, split across GPUs) is not bit-comparable
  to native bf16 on an H100.
* **Padding is numerically correct but not bitwise in bf16** (CPU tests with a tiny real Gemma4 model incl. sliding
  window + KV sharing): in fp32, greedy outputs of a padded batch are **identical** to single-prompt outputs; in bf16 the
  different batch shape changes reduction order, logits move by ~1e-2 and a greedy token can flip **only at near-ties**.
  So batched outputs should match the pilot **in distribution**, not token for token.
* **Distortion check:** `compare_to_pilot` computes the notebook's diagnostics on overlapping conditions — format_scorable
  (≥20 up and ≥20 down), truncation (1 − finished_eos), mean n_up / n_down / new tokens, within-condition repeat Jaccard
  (top-100) and drug specificity (between-drug ÷ within-repeat Jaccard). Pilot baseline (36 generations, 12 conditions):
  **format_scorable 88.9 %, truncation 91.7 %, n_up 222, n_down 224, new tokens 943, within-repeat J 0.227, between-drug J
  0.036, ratio 0.157.** Flags (my engineering tripwires, not from the preprint, never using S1 or GDSC): |Δ| > 10 pp
  format, > 15 pp truncation, > 25 % n_up/n_down, > 0.10 repeat J, > 0.15 specificity ratio. It runs in the speedtest,
  `gather`, and `python modal/modal_cellgemma.py validate --csv …`. The 2-condition speedtest is weak evidence (6
  generations); `--conditions pilot12` reruns all 12 pilot conditions for a proper check.
* Each speedtest also does a **greedy 32-token padding check on the real model** (short prompt alone vs padded next to a
  longer one) and reports the identical-prefix length. Diagnostic only; not saved as results.

## Checkpointing, resume, gather

* Volume `cellgemma-results`: `runs/<run_id>/shards/shard_KK.nNN.csv` (append-only) + `shard_KK.nNN.state.json`.
  After **every generate call**, all reps of its conditions are appended, flushed and fsynced, the state JSON is
  rewritten atomically, and the Volume is committed. A torn last line is truncated on restart.
* Resume = run the same command again. Done keys are read from **all** shard CSVs of the run, so re-running with a
  different `--n-shards` never regenerates a finished condition; only missing reps are generated.
* A shard whose previous launch looks alive (state `running`, heartbeat < 15 min) is skipped; add `--takeover` only when
  `modal app list` shows nothing running.
* `gather` merges shard CSVs (duplicate key → keep the earliest row) into `modal/outputs/<run_id>/cellgemma_raw_outputs.csv`
  with **exactly the pilot/notebook 25 columns in the same order** plus `conds_in_batch, s_per_condition_amortized,
  gpu_name, shard, run_id`. `scripts/score_cellgemma_outputs.py` runs unchanged on it (tested on a 1,989-row fake run).
  Note `gen_seconds_batch` is the time of the whole call; use `s_per_condition_amortized` for speed.

## Cost guard (default cap $25 and 6 GPU-hours per run_id)

1. **Before launch** (`run_tier_a`): reads what is done and what was already spent for this run_id from the Volume,
   takes s/condition from the **measured** speedtest for that GPU (or `--s-per-cond`; a real launch without either is
   refused), and estimates `todo × s/cond × rate + shards × (boot 60 s est. + measured load) × rate`. If that exceeds the
   remaining `--max-usd` or `--max-gpu-hours`, **nothing is launched** unless `--allow-partial`. `--n-shards` > 10 is refused.
2. **Per container:** a budget of `remaining cap / n_shards`; the worker will not *start* a batch whose expected time
   (running average × 1.15) would pass it, and records billed seconds in its state file (so a Modal restart after
   preemption continues the same budget, and later launches subtract earlier spend).
3. **Hard stop:** each container gets a Modal `timeout` equal to its budget, so Modal kills it even if the code hangs.
4. The $ numbers are **estimates from container wall time × list price**. The bill is the truth: `modal billing summary`.
   Speedtest spend is not part of a run_id's cap (≈ $0.3–0.6 each, estimate).

## Estimates for tier A (all ESTIMATES until the speedtest)

Only the T4 pilot is measured (343.8 s/condition, R = 3, one condition per call, emulated bf16). `python
modal/modal_cellgemma.py plan` prints these, H100 rate $4.58/h all-in, 10 shards, load 180 s est.:

| assumption for H100 | s/cond | GPU-h | $ | wall |
|---|---:|---:|---:|---:|
| no batching gain, 344 s / 11 (bandwidth) | 31.3 | 6.4 | **$29.4 → guard refuses at $25** | ~39 min |
| batching gives ~2× | 15 | 3.4 | $15.7 | ~21 min |
| batching gives ~4× | 8 | 2.2 | $9.8 | ~13 min |
| HF decode overhead-bound, 24 seqs/call (my best guess) | 4–5 | 1.2–1.6 | $5.7–7.3 | ~7–10 min |

B200 at $7.78/h all-in costs more per GPU-hour; only worth it if the speedtest shows > ~1.7× the H100 speed (unknown:
HF generate is partly Python/launch bound, so the 2.4× bandwidth edge may not show). The `speedtest` entrypoint prints
H100 and B200 rows from the measured numbers (B200 shown as a /1.0–/1.6 range of the H100 measurement until you run
`--gpu B200`).

## Exact steps once you have a Modal token (you run these; I have not)

All commands from the project root `/workspace/cellgemma-thyroid`. Use the test venv or `pip install modal==1.7.0`.

```bash
# 0. token via environment only (this is the env-var equivalent of `modal token set`; nothing is written to disk)
read -s MODAL_TOKEN_ID && export MODAL_TOKEN_ID          # paste, Enter
read -s MODAL_TOKEN_SECRET && export MODAL_TOKEN_SECRET  # paste, Enter
alias modal=modal/venv_modal_test/bin/modal; PY=modal/venv_modal_test/bin/python
$PY modal/modal_cellgemma.py check-env                   # prints set / NOT set, never the values
modal billing rates --json | head -40                    # re-verify H100/B200 $/s (no compute)
# (set a Workspace budget in the Modal dashboard first; add a payment method there if GPUs are refused)

# 1. weights into the Volume (CPU container, ~15.6 GB, est. a few minutes, < $0.05 est.)
modal run modal/modal_cellgemma.py::download

# 2. speed test: B-CPAP x Docetaxel + B-CPAP x Gemcitabine on one H100 (no H200 upgrade), with a throughput probe
modal run modal/modal_cellgemma.py::speedtest --gpu 'H100!'
#    optional, stronger pilot check (12 pilot conditions):  ... ::speedtest --gpu 'H100!' --conditions pilot12
#    optional B200:                                          ... ::speedtest --gpu B200
#    optional bigger batch:                                  ... ::speedtest --gpu 'H100!' --conds-per-batch 16

# 3. dry run with the measured numbers (reads the Volume, launches no GPU)
modal run modal/modal_cellgemma.py::run_tier_a --dry-run --n-shards 10 --gpu H100 --max-usd 25

# 4. the run (detached: survives closing the terminal); 10 shards = Starter limit
modal run --detach modal/modal_cellgemma.py::run_tier_a --run-id tierA_v1 --n-shards 10 --gpu H100 --max-usd 25 --max-gpu-hours 6

# progress / resume
modal run modal/modal_cellgemma.py::status --run-id tierA_v1
modal run --detach modal/modal_cellgemma.py::run_tier_a --run-id tierA_v1 --n-shards 10 --gpu H100 --max-usd 25   # resume = same command

# gather + download (no GPU) and score
modal run modal/modal_cellgemma.py::gather --run-id tierA_v1         # -> modal/outputs/tierA_v1/cellgemma_raw_outputs.csv
#   alternative: modal volume get cellgemma-results runs/tierA_v1 modal/outputs/tierA_v1 && $PY modal/modal_cellgemma.py merge --dir modal/outputs/tierA_v1
$PY scripts/score_cellgemma_outputs.py modal/outputs/tierA_v1/cellgemma_raw_outputs.csv modal/outputs/tierA_v1/scored

# stop everything
modal app list                     # find the running cellgemma-thyroid app id
modal app stop <app-id>            # terminates all its containers (checkpointed rows are kept)
# (Ctrl-C also stops a non-detached `modal run`)

# spend
modal billing summary              # this month;  modal billing report  for line items;  or the dashboard Usage page
unset MODAL_TOKEN_ID MODAL_TOKEN_SECRET
```

## Not verified without the token / a GPU

* Whether Starter's $30 credit runs GPUs without a payment method on file (Modal docs say a payment method is required).
* Actual H100/B200 speed, load time, prefill/decode rates, peak memory at 24 or 48 sequences per call (all estimates).
* Volume read throughput for 15.6 GB of weights and image build/pull time (BOOT 60 s, LOAD 180 s are guesses).
* That `torch==2.11.0` from PyPI runs on B200 (it should: CUDA 12.8+/13 wheels support Blackwell) — the image is untested.
* That batched outputs on the real model pass the pilot comparison (only the tiny-model padding tests ran).
* GPU availability / queueing for 10 concurrent H100s, and how often Modal preempts.
* `modal run` / app hydration end to end (only offline wiring and `with_options` were checked).

## Fallback (only if Modal is impractical)

RunPod ($10 deposit): an H100/H200 SXM pod with SSH can run the same core (copy `modal/cellgemma_core.py` +
`run_bundle.zip`; the generation/checkpoint code is Modal-free) or the frozen `run_cellgemma.py --mode bf16` unbatched.
An RTX 5090 32 GB holds the 15.5 GB bf16 weights but would need a much smaller batch; unmeasured.
