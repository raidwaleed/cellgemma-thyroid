# EXPLORATORY: real quote for the dose-matched Stage 2 run

**EXPLORATORY.** Operational quote, not part of any lock and not an analysis. Written Friday 25 December 2026, about
18:20 WITA, by a Claude Code session (AI assistant) for Raidh, at his instruction "Quote dose rerun". **Nothing here is
approved and nothing has been spent.** No pod was created to produce it; the figures come from live price and billing
reads plus the measured throughput of attempt 3.

## 0. In plain words

Round 2 asked CellGemma about every drug at 5 µM, but the real experiments used doses from 50 nM to 20 µM. Stage 2
would ask the model again at each experiment's real dose, so we could see whether that mismatch explains the misses.

Three things you should know before the money:

1. **It would test 7 of the 8 pairs, not 8.** Dabrafenib's dose is in neither the GEO record nor the paper, so that
   pair cannot be dose-matched at all. The locked estimate of 3,528 generations is therefore wrong; the real figure is
   **3,084**.
2. **It is a weaker test than Round 2, not a stronger one.** Seven responses instead of eight means less power than
   Round 2's already-modest 39%. Stage 2 answers one narrow question — does the dose mismatch explain the misses? — and
   by the locked protocol it cannot change Round 2's NOT SUPPORTED verdict.
3. **Stage 2 has no protocol and no lock.** Section 13 of the Round 2 protocol defines it in two sentences. Spending
   money and then analysing the results without a locked protocol would discard the discipline that makes Rounds 1 and
   2 worth anything. The design work costs nothing but takes a session's work, and should come first.

**My recommendation: do not buy the full run yet.** Buy the pilot in §3 for about $0.70 first. It is the one
combination that can kill or support the dose explanation on its own.

## 1. What the numbers rest on

**Measured throughput (attempt 3, 25 December, secure A100 SXM 80GB).** 13 conditions / 39 generations in 80.2 s =
**6.17 s per condition**, 2.057 s per generation; peak GPU memory 43.4 GB. Source:
`results/EXPLORATORY_thyroid_round2/run_attempts/ATTEMPT_LOG.md`.

**Set-up time (attempt 3, real timeline).** Bootstrap and CUDA probe to chain start 3 min; install, 15.6 GB weight
download and hash check 1 min 14 s; model load 18.4 s; pull outputs and delete 1 min. Budgeted here as **6 min**.

**Live prices (`get-capacity`, 25 December, about 18:15 WITA), A100 SXM 80GB:** community **$1.39/h**, secure
**$2.19/h**, stock **High** (it was Low on 23 December, when two of the three attempts failed to place).

**Billing actually charged (`list-pod-billing`, same three pods).** Attempt 1 24.90 min $0.5792; attempt 2 19.96 min
$0.7309; attempt 3 12.46 min $0.4563; **total $1.7664**. Effective rates work out at exactly $1.390/h community and
$2.190/h secure. Container disk added $0.0023 over 25 min, i.e. about **$0.006/h for 50 GB** — pennies, and the 10 GB
persistent mount did not appear as a separate charge.

**Balance now: $6.0096** (the earlier $6.0536 reading had not finished settling).

## 2. Scope: 7 combinations, 3,084 generations

Stage 2 regenerates every candidate drug at one pair's real dose in that pair's cell line. Dose is what the prompt
carries, so pairs sharing a line and a dose share one set. From `pair_manifest.tsv`:

| Line | Dose | Serves | Candidates | Generations |
|---|---|---|---|---|
| 8505C | 3 µM | B5 auranofin | 147 | 441 |
| 8505C | 10 µM | B6 U0126 | 147 | 441 |
| 8505C | 20 µM | A3 NU7441 | 146 (panel drug) | 438 |
| CAL-62 | 50 nM | B4 erianin | 147 | 441 |
| CAL-62 | 100 nM | B3 THZ1, and B1's S7 variant | 147 | 441 |
| CAL-62 | 400 nM | B1 THZ531 | 147 | 441 |
| CAL-62 | 10 µM | B7 U0126 | 147 | 441 |
| **8505C** | **A1 dabrafenib** | **not runnable: dose unknown** | — | — |

**Total: 1,028 conditions, 3,084 generations.** At 6.17 s per condition that is **105.7 min** of generation.

**What this still would not fix.** The measured exposures run 6 h to 48 h, and the model's prompt takes a
concentration but no duration. Stage 2 removes the dose mismatch and leaves the time mismatch exactly where it is.

**What it would do to the statistics.** Seven responses split 3 (8505C) and 4 (CAL-62) give 3! x 4! = 144 joint
re-pairings, so the smallest reachable p is 1/144 = 0.0069 and PASS (p <= 0.01) stays reachable — but only just, and
with one response fewer than Round 2 the power is lower than Round 2's 39% against moderate skill.

## 3. Option A: pilot, one combination — RECOMMENDED

**CAL-62 at 100 nM** (THZ1). This is the single most informative combination: a clear miss (rank 100 of 147,
percentile 0.680) with a 50-fold dose gap, and it doubles as B1's sensitivity dose. If dose-matching cannot move
THZ1, the dose explanation is dead and the full run is not worth buying. Erianin's gap is larger (100-fold) but
erianin already fits its own response (rank 7), so moving it would teach us less.

- **441 generations** = 147 conditions x 6.17 s = **15.1 min** of generation.
- Pod time: 6 min set-up + 15 min generation + 2 min pull = 23 min, plus an allowance for one idle gap = **29 min**.
- Community at $1.39/h: **about $0.67 expected**. Auto-stop at 45 min caps it at **$1.04**.
- **Ceiling to approve: $1.10.** That covers the cap plus a failed CUDA probe (about $0.09 each).

## 4. Option B: the full run, 7 combinations

- **3,084 generations** = 105.7 min of generation.
- Pod time: 6 min set-up + 106 min + 2 min pull = 114 min, plus idle allowance = **about 2.0 h expected**. Worst
  realistic case is about 2.3 h: at most +8% if every generation runs to the 1,024-token cap instead of the 92% that
  did in attempt 3, plus idle gaps.
- **Community at $1.39/h: about $2.80 expected.** Auto-stop at 2.5 h caps it at $3.48.
- **Ceiling to approve: $3.70** (the 2.5 h cap plus two failed probes).
- Secure at $2.19/h would be about $4.38 expected, $5.48 at a 2.5 h cap — that leaves $0.53 of the balance, so I do
  not recommend it.

**Pilot then full run:** about **$3.45 expected**, **$4.80 ceiling** in total.

## 5. Why community this time

Attempt 1 failed on a community host whose GPU could not start CUDA. Stock was Low then and is High now, and the
5-second CUDA probe catches that fault in about 4 minutes for roughly $0.09. The deeper risk is a community host
dying partway through a 2-hour run; §6 answers that with checkpointing. At $1.39/h against $2.19/h the saving on
Option B is $1.60, which matters against a $6.01 balance.

The A100 SXM 80GB is also the card every previous run used. The 48 GB cards are cheaper ($0.79/h L40S, $0.33/h
A6000) but peak memory was 43.4 GB, leaving almost no headroom, and a different architecture would put comparability
with the existing outputs at risk for a saving that a slower card would partly eat.

## 6. How the three failures of 23 December would be designed out

1. **Outputs on a persistent mount** (`/workspace`), as in attempt 3. An automatic stop then cannot erase them, which
   is what destroyed attempt 2.
2. **Checkpoint after every condition**, appended to the mount. A host fault or a mid-run stop would cost the current
   condition, not the whole run, and the run could resume from the checkpoint.
3. **A CUDA probe before anything else**, deleting the pod at once on failure, as in attempt 3.
4. **The automatic stop is the hard cost cap**, set just past the expected finish.
5. **Idle billing is the known leak.** Three session restarts cost about 6, 12 and 6 minutes of idle time on the three
   attempts. During a 2-hour generation a restart costs nothing, because the pod is working whether or not I am
   watching; the exposure is the gap before the chain starts and the gap after it finishes. The automatic stop bounds
   the second one at $0.023 a minute on community.

## 7. What I would need from you

- **Approval of a stated ceiling** — $1.10 for the pilot, or $3.70 for the full run, or $4.80 for both.
- Each pod is still created only after that approval, and deleted as soon as its outputs are pulled and hash-checked.

**Before any of it, Stage 2 needs its own protocol and lock**, written and approved the way Round 2's was. I would
rather write that first and quote again against it than spend against a two-sentence sketch.
