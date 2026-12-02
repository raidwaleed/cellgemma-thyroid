# PRE-REGISTRATION: Does CellGemma's predicted transcriptional response to a drug track GDSC drug sensitivity in thyroid cancer lines?

**Written:** Wednesday 2 December 2026, 04:11 (Asia/Makassar, UTC+8).
**Author:** Grok Bot (executor subagent) for Raidh Shaaz Waleed.
**Status when written:** CellGemma has **never been run** on any thyroid prompt. `nvidia-smi` is absent on this box, and the only generate calls ever made are a mocked generator in a unit test (outputs like `+TP53 -MYC`, not model output). No score in section 3 has been computed on real output. The frozen artifacts and SHA-256 hashes are in section 8.

## 0. Blinding statement (what I have and have not seen)
- For the 13 thyroid lines I loaded **only** `DATASET, SANGER_MODEL_ID, DRUG_ID, DRUG_NAME, PUTATIVE_TARGET, PATHWAY_NAME, MIN_CONC, MAX_CONC` from GDSC 8.5 (`scripts/step2a_gdsc_curve_counts_blinded.py`, `usecols`). No LN_IC50, AUC, Z_SCORE or RMSE for these lines was printed, summarised or used in any design choice.
- Disclosures: (i) the Step-1 script `step1_intersect_gdsc_depmap.py` read the full GDSC tables into memory to count unique drugs and cell lines but never referenced a response column or printed one; (ii) a `head -c 600` of the GDSC2 file showed the first three rows, which are non-thyroid lines (PFSK-1, A673, ES5); (iii) I have general background knowledge (e.g. cytotoxic chemotherapy is usually more potent in cell lines than most targeted agents) which could shape expectations but did not drive any panel or scoring choice.
- GDSC responses for the 13 lines will be opened for the first time in Step 4, after the scores are computed and frozen.

## 1. Question, hypotheses and scope
CellGemma (`google/cellgemma-e4b`, Gemma 4 E4B fine-tune; model card https://huggingface.co/google/cellgemma-e4b; preprint https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf, copy in `notes/cellgemma/`) predicts a ranked list of signed residual DEGs (`+GENE` / `-GENE`), ordered by |residual| and alternating up/down (preprint Eq. M.8), relative to a mean-shift baseline given in the prompt. It was **not** trained or validated to predict viability: the preprint uses GDSC/PRISM only as a toxicity *filter* in its GPNMB screen (M.4.1) and cites work that summary statistics match virtual-cell models on drug-response prediction (its ref [57]). This study is therefore an **exploratory external test** of whether a transcriptional-response summary derived from CellGemma carries information about drug sensitivity of thyroid lines.
- **H1 (primary):** Drugs/lines for which CellGemma predicts a stronger "cell-death/stress up and proliferation down" response are more sensitive in GDSC (lower AUC).
- **H0:** no association (or the opposite sign).
- Not claimed: that the predicted genes are correct; that GDSC (72 h viability, GDSC2 8.5) measures what a 24 h transcriptional response reflects; or any clinical meaning.

## 2. Model inputs (frozen)
| Item | Decision | Source / justification |
|---|---|---|
| Lines (13) | 8305C, 8505C, ASH-3, B-CPAP, BHT-101, CAL-62, FTC-133, HTC-C3, IHH-4, ML-1, RO82-W-1, TT, TT2609-C02 | GDSC 8.5 curves and DepMap 26Q3 expression, matched by SANGER_MODEL_ID (`data/processed/depmap_26q3_thyroid_gdsc_overlap.csv`). K5 and KMH-2 excluded (no 26Q3 expression). |
| Drugs | `drug_panel.csv`, 158 drugs (142 GDSC2, 16 GDSC1) | selection rule and provenance in `data/panel/DRUG_PANEL_README.md` |
| Prompt | exactly the model-card template: wrapper `<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n`, tokenised with `add_special_tokens=False`; `{prompt}` = PREAMBLE + `\n\n` + `Drug name: X\nDrug SMILES: Y\nConcentration: 5 uM` + `\n\n` + `Source: ...` + `\n\n` + `Mean Global prediction: ...` + `\nTarget: ` | model card https://huggingface.co/google/cellgemma-e4b; identical string construction in the official Space `engine.py` (`notes/space_ref/`). No cell-name, drug-description or mechanism field (the Space omits them; training randomly dropped fields with p=0.5, preprint M.1.1). |
| Source | top-1,000 genes by expression, value>0, ties by symbol, inside the tahoe decoder gene universe (19,720 genes; 18,937 present in DepMap) | `scripts/step2d_build_model_inputs.py`; the list matches the Step-1 Source file in 995-999 of 1,000 genes |
| Expression scale | DepMap log2(TPM+1) -> TPM -> renormalised over the tahoe universe to depth 1,543 -> log1p | Checked on the shipped controls: every tahoe control cell has sum(expm1(expr)) = 1543.0, matching Tahoe target depth 1,543 (preprint Table M.4). Rank of the top 1,000 is unchanged by this monotone per-sample step; the Mean Global list is not (see below), hence the conversion. |
| **Mean Global prediction** | `max(0, ctrl_scaled + mean_delta_global[tahoe])`, top-1,000 | See 2.1 |
| Concentration | 5 uM fixed (secondary: 0.5 uM) | `DRUG_PANEL_README.md`: top Tahoe dose (Tahoe doses 0.05/0.5/5 uM from `sample_metadata.parquet`); inside GDSC range for 130/158; not tied to GDSC max conc to avoid potency leakage |
| Decoding | `do_sample=True`, `temperature=0.7`, `top_k=64`, `top_p=0.95` (generation_config.json defaults, not overridden), `max_new_tokens=1024` | temperature 0.7 per model card and preprint M.4.1; 1,024 instead of 8,192 purely for compute; truncation keeps the strongest genes because the list is magnitude-ordered. Truncated fraction is reported. |
| Repeats | R=3 per condition (R>=1 acceptable; the preprint screen used 10) | compute plan in `notes/COMPUTE_PLAN.md`; seeds derived from (seed 20261202, line, drug, dose, rep) |
| Precision | fp16 split over 2xT4 (preferred) or 4-bit; abort if logits are not finite | `run_cellgemma.py`; mode is recorded per row |
| Stage-2 decoder | **not used** for any pre-registered score | tahoe/other decoders were trained on single-cell pseudobulk; no DepMap-matched decoder exists (model card: decoders do not transfer across assays). Scores use the generated ranked list only. |
| Controls | one DMSO prompt per line (`Drug name: DMSO`, SMILES `CS(C)=O`, 5 uM) | negative control for S1; used only in diagnostics |

### 2.1 How the required "Mean Global prediction" is handled
No decoder is DepMap-matched (shipped decoders: tahoe, l1000, emeraldbay, sciplex, hepg2, jurkat, k562, rpe1, vcc, norman, parse, dong, tisch). The preprint says that for unseen cell lines/lineages the model is conditioned on the global shift (or no shift) when the cell-line-specific shift is unavailable (M.1.1, "Unseen Cell Lines and Lineages"). Tahoe contains no thyroid line (`cell_line_metadata.parquet` lists 102 distinct cell names across 15 organs, none thyroid), so every thyroid line is such a case.
I use the **tahoe** `mean_delta_global.json` because: (a) it is the largest small-molecule screen in training and the one used for the official Space's drug demo; (b) its gene universe (19,720) covers 18,937 DepMap protein-coding genes; (c) its values are small (range -0.203 to +0.144, SD 0.008 on the log1p scale, only 9 genes > 0.1), so it acts as a mild generic shift, and measured Jaccard overlap between the Source and Mean Global top-1,000 is 0.93-0.96 across the 13 lines (`data/processed/cellgemma_inputs_tahoe_scale/_summary.csv`); (d) the alternatives are worse matched: `l1000` has an 11,923-gene space and bulk LFC-scale deltas (range -1.90 to +2.28) that need a matching bulk control scale I do not have; `sciplex` and `emeraldbay` deltas are even smaller (<=0.074 and <=0.101).
**Limitation:** the control is DepMap bulk RNA-seq rescaled to Tahoe's depth, not a pseudobulked single-cell profile; the model may respond to this distribution shift in unknown ways. **Pre-registered sensitivity (only if budget allows):** Mean Global := Source list (zero shift, the "unconditioned control prediction" regime named in the preprint) on tier A at R=1; and 0.5 uM on tier A at R=1. These are reported as sensitivity, never as replacements.

## 3. Scores (frozen; implemented in `scripts/score_cellgemma_outputs.py`)
Parse the generated text, keep `+`/`-` tokens, upper-case, drop duplicate genes (first occurrence wins), preserve order. `U` = first K=100 up genes, `D` = first K=100 down genes. A generation is scored only if it has >=20 up and >=20 down genes, otherwise NA (reported). Gene sets are intersected with the tahoe universe, arms made disjoint (genes in both arms removed), and frozen in `data/genesets/preregistered_genesets_frozen.json`.

| Set | Definition | Size |
|---|---|---|
| DEATH_STRESS | MSigDB Hallmark `P53_PATHWAY` U `APOPTOSIS` (release 2026.1.Hs) | 305 |
| PROLIF_HALLMARK | Hallmark `E2F_TARGETS` U `G2M_CHECKPOINT` | 310 |
| PROLIF_WHITFIELD | MSigDB c2.cgp `WHITFIELD_CELL_CYCLE_G1_S` U `_S` U `_G2` U `_G2_M` (release 2026.1.Hs) | 573 |

Sources: Liberzon et al. 2015, *Cell Systems* 1:417-425 (Hallmark; doi:10.1016/j.cels.2015.12.004); Subramanian et al. 2005, *PNAS* 102:15545-15550 (MSigDB/GSEA); Whitfield et al. 2002, *Mol Biol Cell* 13:1977-2000 (periodically expressed cell-cycle genes). GMT files downloaded 2 Dec 2026 from data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/.

With `frac(L,S) = |L ∩ S| / |L|`:
- **CD** (death/stress index) = frac(U, DEATH_STRESS) − frac(D, DEATH_STRESS)
- **P** (proliferation-suppression index) = frac(D, PROLIF_HALLMARK) − frac(U, PROLIF_HALLMARK)
- **PRIMARY SCORE S1 = CD + P** (range −2..+2; higher = predicted more death/stress up and proliferation down). The gene-set base rate cancels within each difference.
- **Secondary S2 = S_len** = number of signed genes generated (response-strength proxy; the training target length "is determined by the number of responsive differential shifts", preprint M.1.1; censored at the 1,024-token cap, censoring reported).
- **Secondary S3 = S1_alt = CD + P_alt**, where P_alt uses PROLIF_WHITFIELD (an independent published proliferation source; 110 genes overlap with the Hallmark set).
- CD and P alone are reported descriptively (components, not extra tests).
Per condition (line x drug x dose) the score is the mean over available repeats; replicate SD is kept. Expected direction: S1 higher => more sensitive => **lower AUC / lower LN_IC50** (negative Spearman).

## 4. Step-4 comparison to GDSC (frozen)
**Data:** `GDSC2_fitted_dose_response_27Oct23.csv` (release 8.5), rows with SANGER_MODEL_ID in the 13 lines and DRUG_ID in the panel (GDSC2 drugs only: 142). GDSC1-only drugs (16, incl. cabozantinib, pazopanib, ponatinib) are analysed separately as a descriptive secondary because GDSC1 and GDSC2 are different assays/screens and are not pooled.
**GDSC measure:** **AUC is primary** (bounded 0-1, no extrapolation beyond the tested range, so less distorted by drugs whose IC50 lies outside the concentration window; lower = more sensitive). **LN_IC50 is secondary** (same sign convention; includes extrapolated values). Z_SCORE not used.
**Primary endpoint (per-line across drugs).** For each line l, Spearman ρ_l between S1 (5 uM, mean of repeats) and AUC over GDSC2 panel drugs with both values. Statistic T = mean over 13 lines of ρ_l. Null by **drug-label permutation** (the same random permutation of drug labels applied to the S1 vector of all 13 lines simultaneously, 10,000 draws; lines are not independent so the drug is the unit). One-sided p = P(T_perm <= T_obs). Support for H1 requires **T_obs < 0, p < 0.05, and ρ_l < 0 in >= 9 of 13 lines**. A mean ρ <= −0.30 is called "practically notable" (a convention, not derived). With ~142 drugs the null SD of one ρ_l is ~0.084.
**Mandatory baseline (primary comparison for added value):** B1 = pan-cancer mean AUC of each drug over GDSC2 lines *excluding thyroid* (non-thyroid data only; computed at Step 4). Report (a) ρ(B1, AUC_thyroid) per line, (b) partial Spearman of S1 with AUC controlling for B1. Rationale: the preprint itself cites evidence that summary statistics rival virtual-cell models on drug response, and across-drug rank is dominated by drug potency.
**Secondary 1 (per-drug across lines, the line x drug interaction).** For each GDSC2 drug, after subtracting each line's mean over drugs from both S1 and AUC (removes line main effects), ρ_d across the 13 lines. Statistic = median ρ_d; null by within-drug line-label permutation (10,000 draws); one-sided; requires >=8 lines with both values per drug. Power is low (n=13: |ρ| > ~0.55 for two-sided p<0.05 by the t-approximation), so individual ρ_d are descriptive only. B1 is constant within a drug, so this test is immune to the potency baseline.
**Secondary 2:** same as the primary with S3 (S1_alt) and with S2 (S_len; expected sign also negative).
**Robustness (not tested for significance):** LN_IC50 instead of AUC; drugs with GDSC max conc >= 5 uM only (130); strata by `seen_tier` (single-cell-seen vs L1000-only vs unseen) and by `pathway_group`; repeats R=1 vs all; 0.5 uM and Mean-Global=Source sensitivity runs; DMSO control S1 distribution; fp16 vs 4-bit pilot agreement.
**Diagnostics reported regardless of outcome:** (i) variance partition of S1 into line, drug and residual (a score driven mostly by line identity or constant across drugs means the model ignores the drug); (ii) mean pairwise Jaccard of the top-100 up lists across drugs within a line; (iii) fraction of generations truncated, fraction scored, replicate SD; (iv) seen vs unseen comparison of ρ (descriptive, with the caveat that "unseen" excludes EmeraldBay, which is uncheckable).
**Multiplicity:** one confirmatory test (the primary endpoint). Secondary tests (Secondary 1 and 2, three p-values) are Holm-adjusted and labelled exploratory. Everything else is descriptive.
**Commitments:** a null or opposite-sign result will be reported as such; no switching of score, K, gene sets, measure, line or drug sets after Step 4 begins. Any deviation will be written in a dated "Deviations" section appended below, not by editing this text.

## 5. Step-5 disagreement flags (frozen; hypotheses for follow-up, not findings)
Within each line, convert S1 and "sensitivity" = −AUC to percentile ranks over GDSC2 panel drugs: pm (model) and pg (GDSC).
- **F1 line-level:** *model-over* if pm >= 0.80 and pg <= 0.20; *model-under* if pm <= 0.20 and pg >= 0.80. Require replicate stability: replicate SD of S1 <= the panel median SD (when R>=3).
- **F2 drug-level:** a drug is flagged if the same F1 direction holds in >= 8 of 13 lines (consistent mismatch, likely drug-class effect or training-set gap).
- **F3 line-specific (within drug, after line-centering as in Secondary 1):** rank of S1 vs rank of −AUC among the 13 lines differ by >= 9 places.
Expected count by chance: P(pm>=0.8 and pg<=0.2) = 0.04 per direction, so ~74 per direction over 13 x 142 pairs even for independent scores; the flags are ranked by pm − pg (then replicate stability) and the top 10 per direction per line are reported. Flagged items are annotated with `seen_tier`, pathway group and GDSC max conc to flag likely artefacts (e.g. drug outside the training set, dose mismatch).

## 6. Known threats to validity (declared in advance)
1. **Input distribution shift:** DepMap bulk RNA-seq vs Tahoe/other single-cell pseudobulk; rescaling fixes depth only. Mito/ribosomal genes dominate the top ranks (max scaled log1p value 3.0-4.1 vs ~2 in the Tahoe controls).
2. **Dose/time mismatch:** fixed 5 uM vs GDSC ranges (28/158 drugs have max conc < 5 uM); transcription at ~24 h in training vs 72 h viability.
3. **Seen/unseen is incomplete** (EmeraldBay unchecked; L1000 covers 237 of 374 candidate drugs; the model may know a drug from other fields).
4. **Stochastic decoding:** R=3 vs 10 in the preprint; replicate SD is reported.
5. **Possible ignoring of the drug:** the LM could output a generic response; diagnostic (ii)-(iii) detect it.
6. **Precision:** fp16 on T4 (preflight-checked) or 4-bit (not benchmarked by the authors).
7. **Signature choice:** apoptosis/p53 and cell-cycle sets measure stress and proliferation programmes; many cytotoxic mechanisms (e.g. kinase inhibitors) act more by growth arrest than death, so S1 can miss them. Cell-line identity doubts in thyroid lines (e.g. misidentified lines in the literature) are not modelled; matching is by SANGER_MODEL_ID.
8. **Low drug-level power** (13 lines).

## 7. Order of operations
1. (done) panel, inputs, gene sets, scoring code, run script frozen and hashed (section 8).
2. Raidh or an agent runs `--selftest`, then `--pilot 10`, then the main run; raw CSV is the only artefact allowed to inform completion.
3. Score with `scripts/score_cellgemma_outputs.py` unchanged. Record the hash of the raw CSV.
4. Only then open GDSC response columns for the 13 lines and run Section 4 (new script written then, committed with the results).
5. Step 5 flags per Section 5.

## 8. Frozen artefacts (SHA-256, computed at signing)
```
3cc42e84665d50243a962b5915103e57334cd6cd1da69c4e7c3532baa1fe0e02  drug_panel.csv
e7b2bed870af05d13dae381d78db6eb7b9188204f25480b236ccd996b7f01176  data/genesets/preregistered_genesets_frozen.json
eecaf6dad908334ae885406ec72bdc0646d8917588ed7c219fac92fc5363f596  data/genesets/h.all.v2026.1.Hs.symbols.gmt
170609526c4a52d89f3ce3719b616b199b3b13d8785dc672a593fabb90e72bf2  data/genesets/c2.cgp.v2026.1.Hs.symbols.gmt
3a7e336b01b367093061619f73de00504c3e8db248b717d20c780ca579cc9b05  scripts/score_cellgemma_outputs.py
82f2072abdbd3e6eadf6225bb7acd6ac3269ad4d71f6ba2ce62774b79aaf157e  notebooks/run_cellgemma.py
b37d9f209a04128484b3383d1408e60359d04297f3d814cce9e1ad45d62e5d19  scripts/step2d_build_model_inputs.py
4e7060f0977de901272114eb418b1d0cd3c97292cb8ad83485897d441280707f  scripts/step2f_select_panel.py
2897f6a21faa095f5cc7a2fafce4c974ea2c9cd991040498b44502caa140d85d  scripts/step2a_gdsc_curve_counts_blinded.py
a1aede845f37e3273573fcbc54173c479289d1486172c8796ca3c7063fba8407  data/cellgemma_assets/tahoe/mean_delta_global.json
3b8508d709bff931693c7b917a8bee043f42a37cd3e4fe1d0d99ded6516dd935  data/cellgemma_assets/controls_sample.json
d7dca470f8f635e4dfcc991c142e2bf826f6628d5b4bcad3b7edd58574d76145  data/processed/cellgemma_inputs_tahoe_scale/_summary.csv
e92fa54a0a688a39a2cd8e1c5ee85a6b8a1d046a2053ad1134509d4632d8ab87  data/panel/DRUG_PANEL_README.md
53b673da1f48a5dd1f218a801a4f266a19a7c5465d3b97c64e2e628afc24a226  data/processed/cellgemma_inputs_tahoe_scale/ACH-000058_ML-1.json
e6b840b99fb0163413499f66f3d61c65bf94f3358325d4cb8728aa64494627c3  data/processed/cellgemma_inputs_tahoe_scale/ACH-000174_CAL-62.json
d4199e65098302c741f1c637c9c7778c018b183f5680c53d33ceb604eb883a70  data/processed/cellgemma_inputs_tahoe_scale/ACH-000191_BHT-101.json
11fe521b3c81dd07d81249830025c02b05ca44dc4705eedf2efcfc97373328f2  data/processed/cellgemma_inputs_tahoe_scale/ACH-000456_B-CPAP.json
8781bbfea7568b765f12f90736fbd810acaf8c1ff8a41669bba9295fa822e365  data/processed/cellgemma_inputs_tahoe_scale/ACH-000716_TT2609-C02.json
99d772d5386f40936c7f0e7c174ab5631786744d94d9e5feaf09e63830b7620d  data/processed/cellgemma_inputs_tahoe_scale/ACH-000903_FTC-133.json
82c86c7caa7dbe328dab0d8936e0c707aae89c6b83ff05155302b8335d8ddc8d  data/processed/cellgemma_inputs_tahoe_scale/ACH-001306_8305C.json
89692012e84d4c972cf323531ed41a6886440c808938ad63c517dac41106047b  data/processed/cellgemma_inputs_tahoe_scale/ACH-001307_8505C.json
44f52afbe53be8ffef29656b41e8b8443433dd3ccb3d13cd1ca5d11e042d9b5c  data/processed/cellgemma_inputs_tahoe_scale/ACH-001321_TT.json
24b273ba7074a1ae0185bea74085a67585d80ff687a58664e07aad98f2c96039  data/processed/cellgemma_inputs_tahoe_scale/ACH-001350_HTC-C3.json
c072f58a048f93efb7b2ea44ad9af0a2d4ec8848b6e580f4bb8325f76ff3a358  data/processed/cellgemma_inputs_tahoe_scale/ACH-001384_RO82-W-1.json
8b7f04bda850f89f81b3670bfdfdcce9d8e803e31dce9eeb4e5fddc42205a891  data/processed/cellgemma_inputs_tahoe_scale/ACH-001443_ASH-3.json
0dc38f736be8994f049831e904733f30138d75aba9eba5b5e4216d5c112ceb50  data/processed/cellgemma_inputs_tahoe_scale/ACH-001528_IHH-4.json
```

## 9. Sources used in this document
- CellGemma model card (`notes/cellgemma/README.md`, https://huggingface.co/google/cellgemma-e4b), `generation_config.json`, `config.json`, `controls_sample.json`, `decoders/*/mean_delta_global.json`.
- CellGemma preprint: https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf (Table M.1, M.1.1, M.2.1, Table M.4, M.4.1).
- Official Space source: https://huggingface.co/spaces/google/cellgemma (`app.py`, `engine.py`, copied to `notes/space_ref/`).
- Tahoe-100M: https://huggingface.co/datasets/tahoebio/Tahoe-100M (`drug_metadata`, `sample_metadata`, `cell_line_metadata`); LINCS L1000: GEO GSE92742, GSE70138 (`*_pert_info`); sci-Plex: GEO GSE139944 (sample GSM4150378 hash-table metadata); Srivatsan et al. 2020 *Science* (sci-Plex), Subramanian et al. 2017 *Cell* (L1000) as cited by the preprint.
- GDSC release 8.5 (27 Oct 2023) fitted dose-response and `screened_compounds_rel_8.5_inchi.csv` (https://cog.sanger.ac.uk/cmp/download/, ftp.sanger.ac.uk/pub/project/cancerrxgene/releases/); DepMap Public 26Q3 (Model.csv; OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv); PubChem PUG REST (https://pubchem.ncbi.nlm.nih.gov/).
- Gene sets: MSigDB 2026.1.Hs (Liberzon 2015; Subramanian 2005; Whitfield 2002).
