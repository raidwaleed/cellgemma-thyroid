# EXPLORATORY Round 2: gates checked just before the one-shot `score` stage

**EXPLORATORY.** A record of the state of the checks after the `fetch` stage and before any `score` run, written so that the one failing test is not hidden.
Not part of the lock. Nothing in this file is a result. Checked Friday 25 December 2026, about 15:40 to 15:48 WITA.

| Gate (the protocol's "Gates before running" list) | State |
|---|---|
| `sha256sum -c FROZEN_SHA256SUMS.txt` | 10 of 10 OK (checked before `fetch` and again after the tests) |
| Round 1 `verify-lock` | 14 files, no mismatches |
| Round 2 `verify-lock` | 43 files, no mismatches (before `fetch` and after the tests) |
| Round 2 lock, outputs and G-gen report committed and pushed | yes: lock `a6db76d`; model outputs and G-gen report `4626562`; fetch report `62179c7` |
| Working tree | clean (0 uncommitted paths) after each stage |
| Round 1 tests | 83 passed |
| Round 2 tests (145 in total) | 144 passed, 1 failed (explained below) |
| Money | nothing outstanding: no Runpod pod exists (`list-pods` empty) |

## The one failing test is expected; it is not a defect of the analysis

`tests/test_EXPLORATORY_thyroid_round2.py::test_no_fetch_or_scoring_report_exists_before_the_lock_and_the_go` asserts that none of `fetch_report.json`,
`SCORING_DONE.json`, `run_record.json` and `pair_results.json` exists in `results/EXPLORATORY_thyroid_round2/`. It was written as a guard against running the data
stages before the lock and Raidh's go. `fetch_report.json` now exists because Raidh said "Run fetch" (25 December 2026, about 15:40 WITA), so the guard fails by
design; after `score` it will fail for the other three names too. I did not edit the test, because it is a locked file. The other 144 Round 2 tests pass: 75 in the
main file, all 37 reader tests and all 32 structure-look tests.

## What `fetch` showed (structure only)

All 8 data files matched the sizes and hashes recorded in the structure look. All 8 primary pairs parsed with the sample labels from the locked sample map
(8505C: A1, A3, B5, B6; CAL-62: B1, B3, B4, B7), and so did the secondary pairs B2, B8 and B9 and the sensitivity variants A3 (48 h), B1 (100 nM), B8 and B9 (1 mM).
A2 and B10 were not attempted (they were not part of the approved structure look). Gene-ID mapping rates to the locked HGNC table: 68% to 75% for the Ensembl-ID
files, 93% to 97% for the gene-symbol files. See `fetch_report.json` and `fetch_stdout.txt`. No expression value was printed or saved in the repo.

## Still to do (each with its own yes from Raidh)

The one-shot `score` stage (gates, primary test, secondary endpoints, tables, run record), then `ANALYSIS.md` with the verdict exactly as in protocol section 6.6.
