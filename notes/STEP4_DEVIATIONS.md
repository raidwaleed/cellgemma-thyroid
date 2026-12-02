# Deviations from notes/PREREGISTRATION.md at Step 4 (written 3 Dec 2026, 00:44 Asia/Makassar)
The prereg says deviations are appended to PREREGISTRATION.md. That file is frozen (sha256 5c606fa6…f04, unchanged), by
Raidh's instruction, so they are listed here instead. None of these was chosen after seeing GDSC-vs-model results.
1. **Drug set.** Only tier A was run (run_order <= 50: 46 GDSC2 + 4 GDSC1 drugs), not all 142 GDSC2 drugs. The
   primary test uses 44-46 drugs per line. The empirical null SD of T was 0.085 (prereg expected ~0.084 for one rho_l
   with 142 drugs; per-line rho with 46 drugs has null SD ~0.15).
2. **Precision/hardware.** Native bf16 on 1x A100 80GB (Runpod) with batched left-padded HF generate, not fp16 on 2xT4
   or 4-bit. "fp16 vs 4-bit pilot agreement" is not applicable; instead the Kaggle T4 pilot (bf16) and the Runpod run
   were compared on the 12 shared conditions (tripwire verdict CONSISTENT, results/tierA_runpod/merge_report.json).
3. **Sensitivity runs not done:** 0.5 uM and Mean-Global := Source (marked "only if budget allows"; Step 4 was $0).
4. **Blinding disclosure.** Step 3 (2 Dec 2026, 04:25) tabulated the measured GDSC AUC/LN_IC50 for the 13 lines into
   data/processed/ before the model was run. Its notes say no comparison to any model output was made. Scores were
   computed by the frozen scorer (sha256 3a7e336b…) before this Step-4 script was written.
5. **pathway_group strata:** 2-5 drugs per group, so per-line rho within a group was not computed; an EXPLORATORY
   percentile-gap table by group replaces it.
6. Conditions with no scored repeat (ML-1 Pyridostatin, B-CPAP Camptothecin, B-CPAP LY2109761; and GDSC1 B-CPAP
   Doxorubicin) and line x drug pairs with no GDSC2 curve (ML-1 HKMTI-1-005, TT LY2109761, TT Niraparib) are dropped
   pairwise for that line only. 592 of 598 GDSC2 line x drug pairs are analysed.

## Addendum, 3 Dec 2026 ~02:45 WITA: full 142-drug run (resolves deviation 1)
7. **Remaining 96 GDSC2 drugs run after the tier-A result was known.** Approved by Raidh (cap $8; cost $4.37). Same frozen
   inputs, settings, scorer, GDSC file and tests; only the drug set grew to the preregistered 142 GDSC2 drugs. The 12
   remaining GDSC1-only drugs were not run. Primary on 142 drugs: T = -0.013, p = 0.399, 8/13 lines < 0 -> H1 still not
   supported. Details: `results/step4_full142/ANALYSIS.md`, run record `results/rest_gdsc2_runpod/run_state.json`.
8. Hardware for that run: 2x A100-SXM4-80GB on hosts with CUDA 13.2 (tier A hosts: same GPU and image; host CUDA not
   recorded then). Secure cloud only (community had no stock).
9. `scripts/step4_compare_gdsc.py` / `step4_summary_table.py` gained optional environment overrides (input paths, output
   folder, max run_order); defaults reproduce the tier-A run (T +0.03220 vs committed +0.03227: float-tie noise).
