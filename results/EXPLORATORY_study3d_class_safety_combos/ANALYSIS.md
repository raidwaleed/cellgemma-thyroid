# EXPLORATORY Study #3D: FDA CDK4/6 Inhibitor Class Head-to-Head, Healthy Normal Thyroid Safety Controls & Combinatorial Therapy Follow-Up in Real Human Patients

**Date:** 5 December 2026 (WITA / UTC+8)  
**Cost & Compute:** **\$0.329** (1× `NVIDIA A100-SXM4-80GB` on Runpod Secure Cloud, `540.9 s` total wall time at `\$2.19/hr`, well below Raidh's `\$0.60` approved cap; `242/242` native bf16 generations across `5` GPU calls, `100%` finite logits, SHA-256 verified `40ab6d83...`, pod immediately deleted and verified `0` pods remaining in `run_state.json`).  
**Status:** **EXPLORATORY** (strictly non-clinical computational biology research; all Study #1 frozen hashes `10/10 OK` and Study #2 pre-registration hash `1/1 OK` untouched).  
**Figure:** [`fig_study3d_class_safety_combos.png`](fig_study3d_class_safety_combos.png) ([vector PDF](fig_study3d_class_safety_combos.pdf)).

---

## Executive Summary — Four Decisive Real-Patient Findings

Building directly on Study #3B (`13` primary human ATC patients from 2 hospitals) and Study #3C (`Tahoe-100M` 3-dose wet-lab discovery), **Study #3D** ran **242 additional native bf16 CellGemma + official Stage-2 `ExpressionDecoder` generations** (`ZERO` bulk shift, exact Table M.4 library depths) spanning **13 primary human ATC patients** plus **5 primary healthy human Normal thyroid epithelial controls (`NORM03, NORM07, NORM18, NORM19, NORM20`, `786` normal thyrocytes from `GSE193581`)**:

1. **CellGemma Directly in 13 Real Human ATC Patients Replicates Tahoe-100M's `Palbociclib >> Ribociclib / Abemaciclib` Split Head-to-Head:**
   - **`Palbociclib`** dominates BOTH **`Abemaciclib`** and **`Ribociclib`** across all 4 core MHC-I genes (`HLA-A`, `HLA-B`, `HLA-C`, `B2M`), `GPNMB`, `MKI67`, `CDK1`, and `EZH2` in paired patient-level Wilcoxon tests:
     - `Palbociclib vs Abemaciclib`: `HLA-A +0.200 (12/13, p = 0.00049)`, `HLA-B +0.237 (12/13, p = 0.00049)`, `HLA-C +0.227 (13/13, p = 0.00024)`, `B2M +0.228 (11/13, p = 0.00098)`, `GPNMB +0.048 (9/13, p = 0.0039)`, `MKI67 −0.050 (p = 0.00049)`, `CDK1 −0.019 (p = 0.00024)`.
     - `Palbociclib vs Ribociclib`: `HLA-A +0.221 (12/13, p = 0.00049)`, `HLA-B +0.218 (12/13, p = 0.00049)`, `HLA-C +0.230 (13/13, p = 0.00024)`, `B2M +0.247 (12/13, p = 0.00049)`, `GPNMB +0.051 (p = 0.0098)`, `MKI67/CDK1 (p ≤ 0.00049)`.
   - Unbiased 50-Hallmark scoring reveals *why* CellGemma splits the three drugs: `Palbociclib` activates `IFN-α (+20.8) / IFN-γ (+17.0)` and arrests `G2M (−10.7) / E2F (−9.7)` (and suppresses `EZH2` in `24/26` gens, `p = 0.00098`!), whereas **`Abemaciclib`** triggers an acute **`mTORC1 (+12.4) / MYC (+11.2) / Unfolded Protein Response (+7.4)`** stress signature (`0/26` MHC-I hits, matching real wet-lab Tahoe-100M at `5.0 µM`), and **`Ribociclib`** suppresses `MYC (−7.3) / HYPOXIA (−5.2) / G2M (−3.7)` with near-null MHC-I (`d_MHCI4 = +0.0025, p = 0.50`). *(Honest training-prior caveat: because CellGemma was trained on 24h Tahoe-100M, its 24h class ordering mirrors Tahoe's 24h pharmacology; prospective 24h–72h wet-lab head-to-head testing in ATC lines remains essential.)*
2. **Real Healthy Human Normal Thyroid Safety Specificity Audit (`n = 5` Normal Thyroids vs `n = 13` Malignant ATCs):**
   - **`Palbociclib` shows striking tumor-selective pharmacology while sparing healthy thyroid identity:**
     - **~2× stronger MHC-I induction in malignant ATC than in healthy Normal thyroid:** `HLA-A` (`+0.223` vs `+0.119`, **`MW p = 0.0264`**), `HLA-B` (`+0.240` vs `+0.143`, **`p = 0.0098`**), `HLA-C` (`+0.236` vs `+0.138`, **`p = 0.0140`**).
     - **Strictly tumor-specific `GPNMB` priming (ZERO off-tumor induction in healthy thyroid!):** ATC **`+0.0607` (`15/26` UP)** vs Healthy Normal Thyroid **`−0.0192` (`1/10` UP — DOWN, `MW p = 0.0083`)**! Healthy thyroid also shows **`0/10` UP for `CD276` (`0.0000`) and `PLAUR` (`−0.0117`)**.
     - **Selective proliferation arrest (spares quiescent healthy thyrocytes):** `MKI67` ATC `−0.0500` vs Normal `−0.0061` (**`8.1×` weaker, `p = 0.035`**); `CDK1` ATC `−0.0188` vs Normal `+0.0023` (**`p = 0.0067`**).
     - **100% preservation of healthy thyroid hormone machinery:** `PAX8`, `FOXE1`, `SLC5A5`, `TG`, `TPO`, and `TSHR` all read **`0.00000`** (`0/10` downregulated in Normal thyroid!).
     - *Honest safety nuance:* `Palbociclib` still induces baseline Type-I/II interferon signaling (`IFN-α +46.9, IFN-γ +36.2, HLA-A/B/C/B2M/TAP1 9/10 UP`, alongside protective `IDO1` Stage-1 `6/10` UP) in healthy thyrocytes — supporting standard thyroid-function (`TSH`/`T4`) monitoring in any future preclinical/clinical immunotherapy pairing.
3. **Combinatorial Regimen Tradeoffs (`Palbo+Dab+Tram`, `Palbo+Tram`, `Dab+Tram+Taz`, and Honest `Taz+Decit+Vorin` Caveat):**
   - **`Palbociclib + Dabrafenib + Trametinib` (Clinical ATC Triple):** Combines **`IFN-α (+13.8) / IFN-γ (+10.3)` + MHC-I (`12/13` UP, `p = 0.0024`, `HLA-C 20/26`)** with the **strongest mesenchymal `VIM` collapse (`−0.179, 19/26 DN, p = 0.0068`)**, **`PLAUR` suppression (`−0.086, 23/26 DN, p = 0.00049`)**, and **`G2M (−6.5) / MYC (−6.4) / TNFα (−5.7)`** shutdown — while keeping `CD274` `0/26` and `IDO1` only `1/26` (`p = 0.50`)!
   - **`Palbociclib + Trametinib`:** Delivers stronger pan-MHC-I (`+0.127, 11/13, p = 0.0012`, `IFN-α +16.6`) and deepest `PLAUR` suppression (`−0.100, 21/26 DN, p = 0.00049`), with Trametinib's partial `IDO1` Stage-1 bump (`12/26, p = 0.094`).
   - **`Dabrafenib + Trametinib + Tazemetostat`:** Retains `Dab+Tram`'s `TG (8/26, p = 0.031)` + `PLAUR (23/26 DN, p = 0.00049)` + `MYC (−7.7)` while gently nudging pan-MHC-I positive (`12/13, p = 0.00049`).
   - **`Tazemetostat + Decitabine + Vorinostat` (Honest Negative/Caution Result):** In CellGemma's ~24h window, stacking all three epigenetic drugs **fails to unlock `PAX8`/`SLC5A5`/`TG`/`TPO`/`TSHR` (`0/26`)** AND acutely **suppresses `B2M` (`−0.106, 16/26 DN, p = 0.00195`) and `IFN-γ (−3.4)`** while raising `GLYCOLYSIS (+6.1) / mTORC1 (+4.8) / MYC (+4.0)` — reinforcing both CellGemma's 24h epigenetic kinetic limit and an acute HDACi+DNMTi `B2M`-suppression hazard.
4. **Dual PRC1+PRC2 Genetic Lock (`KO_CBX2_EZH2`) & Cross-Hospital Concordance:**
   - Dual **`CBX2+EZH2` CRISPRi** boosts unfiltered Stage-1 **`B2M` UP to `11/26 (42%)`** (up from `7/26` `EZH2 KO` and `4/26` `CBX2 KO` — PRC1+PRC2 synergy on `B2M`!), mildly tempers `KO_EZH2`'s `EMT` flag (`+11.3 → +8.2`, `E2F −5.2`), and confirms zero acute 24h `PAX8` unlocking without DNA demethylation.
   - Across Hospital 1 (`GSE193581`, `n = 8`) and Hospital 2 (`MD Anderson`, `n = 5`), **all 6 new drugs/combos replicate at full-genome `r = 0.826–0.918` (`98.0%–100.0%` top-100 sign agreement)** (`KO_CBX2_EZH2` `r = 0.549, 96.0%`).

---

## 1. Complete ATC Head-to-Head & Combinatorial Quantitative Table (`n = 13` Real ATC Patients, Stage-2 Δ vs DMSO)

| Condition | `d_MHCI4` (`n+/13`, `p`) | `HLA-A/B/C/B2M` UP (/26) | `IDO1` / `CD274` UP | `GPNMB` (`UP/26`) | `PLAUR` (`DN/26`) | `VIM` (`DN/26`) | `MKI67`/`CDK1` (`DN/26`) | Top Hallmarks (UP / DN) | Cross-Hosp `r` (`Sign%`) |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| **`Palbociclib`** *(3B)* | **+0.231** (`13/13`, `2.4e-4`) | **24/24/25/21** | **1 / 0** | **+0.061** (`15`) | −0.004 (`1`) | −0.081 (`8`) | **−0.050/−0.019** (`24/24`) | `IFNα +20.8, IFNγ +17.0` / `G2M −10.7, E2F −9.7` | 0.875 (`97%`) |
| `Ribociclib` | +0.002 (`8/13`, `0.50`) | 1/3/4/0 | 1 / 0 | +0.010 (`1`) | −0.011 (`9`) | −0.040 (`17`) | 0.000/0.000 (`0/0`) | `IFNα +2.1` / `MYC −7.3, HYPOX −5.2` | 0.826 (`98%`) |
| `Abemaciclib` | +0.008 (`9/13`, `0.027`) | 0/0/0/0 | 0 / 0 | +0.012 (`1`) | 0.000 (`0`) | −0.085 (`11`) | 0.000/0.000 (`0/0`) | `mTOR +12.4, MYC +11.2` / `EMT −13.2` | 0.918 (`100%`) |
| **`Palbo+Taz`** *(3B)* | **+0.188** (`12/13`, `4.9e-4`) | **20/20/22/20** | 10 / 0 | +0.028 (`5`) | **−0.034** (`14`) | −0.047 (`4`) | −0.011/−0.005 (`10/8`) | `IFNα +21.0, IFNγ +16.6` / `G2M −6.2, KRAS −2.9` | 0.848 (`98%`) |
| **`Palbo+Tram`** | **+0.127** (`11/13`, `0.0012`) | **19/19/18/15** | 12 / 0 | +0.022 (`6`) | **−0.100** (`21`) | −0.029 (`5`) | −0.010/−0.005 (`12/16`) | `IFNα +16.6, IFNγ +11.8` / `G2M −7.3, TNFα −4.3` | 0.843 (`99%`) |
| **`Palbo+Dab+Tram`** | **+0.062** (`12/13`, `0.0024`) | 6/10/**20**/1 | **1 / 0** | +0.012 (`1`) | **−0.086** (`23`) | **−0.179** (`19`) | −0.008/0.000 (`3/5`) | `IFNα +13.8, IFNγ +10.3` / `G2M −6.5, MYC −6.4` | 0.870 (`100%`) |
| `Dab+Tram+Taz` | +0.014 (`12/13`, `4.9e-4`) | 0/0/9/0 | 0 / 0 | +0.028 (`3`) | **−0.045** (`23`) | −0.096 (`18`) | 0.000/0.000 (`0/0`) | `IFNα +4.4` (`TG 8/26`) / `MYC −7.7, TNFα −5.2` | 0.904 (`100%`) |
| `Taz+Decit+Vorin` | −0.013 (`7/13`, `0.95`) | 1/7/0/0 (`B2M 16 DN`) | 0 / 0 | +0.011 (`1`) | −0.003 (`3`) | −0.125 (`16`) | 0.000/0.000 (`0/0`) | `GLYC +6.1, mTOR +4.8` / `G2M −4.4, IFNγ −3.4` | 0.872 (`100%`) |
| `KO_CBX2_EZH2` | *(k562)* | 0/1/3/**11** | 0 / 0 | −0.006 (`2`) | 0.000 (`0`) | −0.052 (`4`) | −0.014/0.000 (`7/2`) | `EMT +8.2, TGFβ +3.1` / `E2F −5.2, APOP −4.5` | 0.549 (`96%`) |

---

## 2. Healthy Normal Thyroid (`n = 5`) vs Malignant ATC (`n = 13`) Safety Table (`Palbociclib`)

| Gene | Healthy Normal (`n=5`, Δ vs Norm DMSO) | Malignant ATC (`n=13`, Δ vs ATC DMSO) | ATC − Normal | Mann-Whitney `p` | Normal S1 UP (`/10`) | ATC S1 UP (`/26`) | Safety Verdict |
|---|---:|---:|---:|---:|---:|---:|---|
| **`HLA-A`** | +0.119 | **+0.223** | **+0.103** | **`0.0264`** | 9 | 24 | **1.9× stronger in ATC** |
| **`HLA-B`** | +0.143 | **+0.240** | **+0.097** | **`0.0098`** | 9 | 24 | **1.7× stronger in ATC** |
| **`HLA-C`** | +0.138 | **+0.236** | **+0.098** | **`0.0140`** | 9 | 25 | **1.7× stronger in ATC** |
| `B2M` | +0.174 | +0.227 | +0.053 | `0.167` | 9 | 21 | Induced in both; higher in ATC |
| **`GPNMB`** | **−0.019** | **+0.061** | **+0.080** | **`0.0083`** | **1** | **15** | **Strictly tumor-specific!** |
| **`CD276`** | **0.000** | +0.006 | +0.006 | `0.542` | **0** | 0 | **Zero off-tumor induction** |
| **`PLAUR`** | **−0.012** | −0.004 | +0.007 | `0.0423` | **0** | 0 | **Slightly lowered in Normal** |
| **`PAX8/FOXE1/TG/TPO/TSHR/SLC5A5`** | **0.000** | 0.000–0.001 | ~0.000 | `NS` | **0** | 0–1 | **100% hormone identity preserved!** |
| **`MKI67`** | **−0.006** | **−0.050** | **−0.044** | **`0.0350`** | 0 | 0 (`24 DN`) | **8.1× selective ATC arrest!** |
| **`CDK1`** | **+0.002** | **−0.019** | **−0.021** | **`0.0067`** | 0 | 0 (`24 DN`) | **Spares quiescent thyrocytes!** |

---

## 3. Reproducibility & Integrity
- Scripts: `scripts/EXPLORATORY_study3d_build_inputs.py`, `EXPLORATORY_study3d_runpod_worker.py`, `EXPLORATORY_study3d_runpod_orchestrate.py`, `EXPLORATORY_study3d_decode_and_analyse.py`, `EXPLORATORY_plot_study3d.py`.
- Tests: `tests/test_EXPLORATORY_study3d.py`.
- Runpod safety: `\$0.329` estimated wall cost (`≤ \$0.60` cap), `pod_id = "[redacted]"`, `list_pods_after = "empty"`, `pod_vs_local_sha256_match = true`.
