# EXPLORATORY thyroid reality check: automatically generated result tables

Generated 2026-12-22 08:35:37 WITA by `scripts/EXPLORATORY_thyroid_reality_check.py score`. Verdict rule: protocol section 8. Numbers only; the narrative is written separately in `ANALYSIS.md`.

## Verdict

**NOT SUPPORTED** (k = 2 informative primary pairs, 1 successes at rank <= 14 of 146).
Chance of this many or more successes by luck (nominal per-pair chance 0.0959): 0.18259.
S11 (descriptive): the same chance using each pair's own shuffled-z null rate: 0.16753 (rates: P1 0.090, P2 0.085).

## Pairs

| ID | tier | line | drug scored | series | status | n genes (U) | G1 r_SB | G2 MAPK down | rank of 146 | success | rho |
|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | primary | B-CPAP | Dabrafenib | GSE171483 | informative | 10172 | 0.966 | 7 of 7 | 130 | False | -0.050 |
| P2 | primary | CAL-62 | Niraparib | GSE217620 | informative | 7934 | 0.897 | n/a | 3 | True | 0.201 |
| P3 | primary | TT | Dinaciclib | GSE114069 | uninformative: data not usable (cannot assign control columns unambiguously (replicates found: {})) | n/a | n/a | n/a | n/a | n/a | n/a |
| S-a | secondary | 8505C | PLX-4720 | GSE178267 | uninformative: data not usable (file for GSE178267 unavailable) | n/a | n/a | n/a | n/a | n/a | n/a |
| S-b | secondary | B-CPAP | PLX-4720 | GSE171483 | informative | 10172 | 0.970 | 8 of 8 | 143 | False | -0.076 |
| S-c | secondary | TT | Dinaciclib | GSE114069 | uninformative: data not usable (cannot assign control columns unambiguously (replicates found: {})) | n/a | n/a | n/a | n/a | n/a | n/a |

## Secondary endpoints (descriptive; none can change the verdict)

S1 exact one-sided chance of a mean rank this good or better (informative primary pairs): 0.41180

| ID | S2 Pearson-winsorised rank | S2 vote-weighted mean-z rank | S3 class members | S3 best class rank | S3 success (chance) | S5 DMSO position | S5 mean-template position | S9 line rank of 13 | inverted (bottom 14) | S11 null P(rank<=14) | S11 shuffle p of observed rank |
|---|---|---|---|---|---|---|---|---|---|---|---|
| P1 | 123 | 128 | Dabrafenib, SB590885, PLX-4720 | 71 | False (0.263) | 90 | 6 | 13 | False | 0.0904 | 0.8965 |
| P2 | 2 | 3 | Niraparib, Olaparib, Veliparib, Rucaparib | 3 | True (0.335) | 125 | 1 | 4 | False | 0.0848 | 0.0164 |
| S-b | 140 | 140 | Dabrafenib, SB590885, PLX-4720 | 63 | False (0.263) | 90 | 6 | 13 | True | 0.0896 | 0.9839 |

S8 confusion matrix (percentile of each true drug, using the row's own line and measured response):

| measured response | Dabrafenib | Niraparib | Dinaciclib | PLX-4720 |
|---|---|---|---|---|
| P1 | 0.890 | 0.027 | 0.801 | 0.938 |
| P2 | 0.712 | 0.021 | 0.952 | 0.760 |
| S-b | 0.959 | 0.027 | 0.747 | 0.979 |

S10 MAPK genes, P1 (mean vote of the model for the true drug; measured z):

| gene | mean vote | z |
|---|---|---|
| PHLDA1 | 0.00 | -6.23 |
| SPRY2 | 0.00 | n/a |
| SPRY4 | 0.33 | n/a |
| DUSP4 | 0.00 | -1.54 |
| DUSP6 | 0.00 | -20.62 |
| CCND1 | 0.33 | -11.52 |
| EPHA2 | 0.00 | -7.32 |
| EPHA4 | 0.00 | n/a |
| ETV4 | 0.00 | -13.69 |
| ETV5 | 0.00 | -9.39 |

S10 MAPK genes, S-b (mean vote of the model for the true drug; measured z):

| gene | mean vote | z |
|---|---|---|
| PHLDA1 | -0.67 | -4.02 |
| SPRY2 | 0.00 | n/a |
| SPRY4 | 0.00 | -3.96 |
| DUSP4 | 0.00 | -4.30 |
| DUSP6 | 0.00 | -11.21 |
| CCND1 | 0.00 | -10.29 |
| EPHA2 | 0.00 | -8.46 |
| EPHA4 | 0.00 | n/a |
| ETV4 | 0.00 | -10.92 |
| ETV5 | 0.00 | -6.55 |
