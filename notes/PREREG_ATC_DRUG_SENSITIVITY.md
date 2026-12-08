# PRE-REGISTRATION (DRAFT) — Selective drug sensitivity of anaplastic and other thyroid carcinoma lines in public drug screens

**Status:** DRAFT for the reviewer to freeze BEFORE any response value of any screen is analysed. EXPLORATORY; hypothesis-generating only; no clinical claim.
Prepared 8 Dec 2026 by an AI assistant for Raidh at $0 (CPU, public data only). Nothing was published, committed or pushed by the preparer.
This file carries no `.sha256.txt`; the reviewer freezes it (`notes/PREREG_ATC_DRUG_SENSITIVITY.sha256.txt`, same format as the other preregistrations). The analysis script refuses to run without a matching hash file.
**No per-drug result of any kind has been computed or viewed.** See section 1 for exactly what was and was not looked at.

## 0. Summary of the design
For every drug in five public screens (GDSC1, GDSC2, PRISM Repurposing primary and secondary, CTRPv2) test whether the thyroid lines are more sensitive than all non-thyroid lines, using a rank statistic (probability of superiority theta), a robust standardised median difference (delta) and an exact permutation p over equal-size random line sets, Benjamini-Hochberg q within screen and line set. A drug is a **lead** only if selective in at least **two independent screening families** (GDSC / PRISM / CTRPv2), and only families whose screen passes **positive-control gates** (BRAF and MEK inhibitors must be selective for BRAF/MAPK-mutant lines pan-cancer) are allowed to vote. If fewer than two families pass the gates the analysis is declared uninformative and no lead is named. Target-class enrichment uses the screens' own annotations. The join to the CRISPR-dependency track is a fixed set-intersection rule (section 11).

## 1. What the repo already did (so this is not a duplicate) and what the preparer has seen
Read: `notes/GDSC_SENSITIVITY_TABLE.md`, `notes/DATA_PROVENANCE.md`, `notes/PREREGISTRATION.md` section 0 and 4, `notes/STEP4_DEVIATIONS.md`, `data/panel/DRUG_PANEL_README.md`, `results/EXPLORATORY_tahoe_gdsc2_ceiling/ANALYSIS.md` (header and headline paragraphs), `notes/PAPER_DRAFT.md` (abstract and method headings), `notes/PREREG_HELDOUT_MIXSEQ.md` (style).
* **Already done with GDSC thyroid data (Paper 1, CellGemma):** 13 thyroid lines with a 26Q3 expression profile (8305C, 8505C, ASH-3, B-CPAP, BHT-101, CAL-62, FTC-133, HTC-C3, IHH-4, ML-1, RO82-W-1, TT, TT2609-C02; K5 and KMH-2 were dropped there for lack of expression) x a 158-drug panel (`drug_panel.csv`, 142 GDSC2 + 16 GDSC1, selected for coverage and mechanism-group balance, with SMILES) were tabulated (`data/processed/gdsc85_thyroid13_panel158_*`; AUC, LN_IC50, RMSE, official Z_SCORE; assigned dataset only, never pooled). The raw GDSC1 file is NOT on disk in the repo (git-ignored `data/gdsc/GDSC*`; only GDSC2 csv/xlsx are). These tables were used to test whether CellGemma-predicted transcriptional scores track GDSC AUC (primary test null; follow-ups: Tahoe x GDSC2 45-line ceiling analyses, input-shift test, MIX-Seq held-out tests). The only baseline built from non-thyroid GDSC lines was the per-drug potency covariate B1 for that model test.
* **Not done anywhere in the repo (as far as the notes I read show):** a per-drug test of whether thyroid (or ATC) lines are more sensitive than other cancer lines; any use of PRISM or CTRPv2; any genotype-stratified (BRAF vs RAS) thyroid sensitivity analysis; target-class enrichment of thyroid selectivity; any dependency/drug join. This pre-registration is therefore new work and uses all drugs of each screen, not the 158-drug panel.
* **Blinding disclosure (not a blind design for the repo as a whole):** per-line GDSC AUC/LN_IC50 for the 13 lines x 158 drugs exist in `data/processed/` and were read by earlier steps; the preparer did NOT open them. The preparer's exposure to response values is limited to: header plus the first one or two data rows of the GDSC2 csv (PFSK-1, A673; shown in an earlier head command), header plus first two data rows of the PRISM secondary curve-parameter file (two non-thyroid lines, one compound), and a one-off numerical identity check between two copies of the GDSC1 file (maximum absolute difference of AUC and LN_IC50 over all 333,161 rows, no per-drug view). Everything else the preparer computed is membership/shape: line identity, counts of non-missing cells, genotype flags, group sizes, drug-name overlaps; plus the synthetic power simulation (section 12) and a plumbing test of the script on real file structure with the response values replaced by random noise.
* Dependency-track exposure: for the join (section 11) the preparer saw only the column headers and row counts (3 data rows in each of `primary_ATC_top50_passing.csv` and `primary_ATC_all_passing.csv`) of files in `results/EXPLORATORY_atc_dependencies/`; no gene symbol or value from them.

## 2. Question
Which drugs, and which drug target classes, are more active in anaplastic thyroid carcinoma (ATC) lines (primary) and in thyroid carcinoma lines in general (secondary) than in other cancer lines, in a way that replicates across independent screens, and do those drugs' targets coincide with the ATC CRISPR dependencies of the sister track? Descriptive subquestion: do BRAF-V600-mutant and RAS-hotspot-mutant thyroid lines differ?

## 3. Data (frozen by sha256; all under the git-ignored `data/atc_drug_sensitivity/` unless stated)
`data/atc_drug_sensitivity/` is excluded through `.git/info/exclude` (local, untracked; no tracked file was edited). No downloaded file is committed.

| screen / table | source | file | bytes | sha256 |
|---|---|---|---:|---|
| GDSC2 release 8.5 (27 Oct 2023) fitted dose-response | already in repo (Cell Model Passports) | `data/gdsc/GDSC2_fitted_dose_response_27Oct23.csv` | 36,555,205 | `73d968832cbaffeeab73793eb1f1970a5f076398b285d9cb37ffd783296ab1b4` |
| GDSC1 release 8.5 (27 Oct 2023), Passports copy, converted to csv by pandas | `https://cog.sanger.ac.uk/cmp/download/GDSC1_fitted_dose_response_27Oct23.xlsx` | `gdsc1_rel8.5_cmp_passports/…xlsx` | 30,348,857 | `6dfad242263d93b6814cc51146b15346d3c69abe1aba834a0977ba9e3fd3b6a5` |
| (its csv; used) | derived | `gdsc1_rel8.5_cmp_passports/GDSC1_fitted_dose_response_27Oct23.csv` | 50,010,765 | `7211a8162faf50be8d4b54424454f9deba1bd113429463be3b9cd35477da3777` |
| GDSC1 same release, cancerrxgene site copy (not used; numerically identical on AUC and LN_IC50 for all 333,161 (model, drug) pairs, max abs difference 1.1e-16) | `https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC1_fitted_dose_response_27Oct23.xlsx` | `gdsc1_rel8.5/…xlsx` | 29,353,210 | `837b0686500fde75179e490de08f034abd9f882d8b0253d637bafe83e156dafd` |
| GDSC drug annotation with InChIKey (matching key) | repo | `data/gdsc/screened_compounds_rel_8.5_inchi.csv` | | `16fb779bf55a0171ef388d1764d074db28c12e3e28ddc74516816dfd2568061d` |
| PRISM Repurposing 20Q2 primary screen (single dose, 2.5 uM, replicate-collapsed log-fold-change) | figshare article 20564034 v1, posted 2022-08-23, doi 10.6084/m9.figshare.20564034.v1 (`ndownloader.figshare.com/files/36794580`; md5 `8f3eb7c32f4e4e35d6c623e1605f1c1d` matches the record) | `prism_20q2_primary/prism-repurposing-20q2-primary-screen-replicate-collapsed-logfold-change.csv` | 46,663,573 | `76c66a52115ed1653cc0e609f5cd0c676f5c2076beca9e585ca3f44649a1784c` |
| primary treatment info (names, moa, target) | figshare file 36794583 | `…primary-screen-replicate-collapsed-treatment-info.csv` | 1,312,286 | `f92e58eb04b0db5c35412b08c50446078de153a2f6a5b862cdb89f532ed29bc5` |
| primary cell-line info / readme | figshare 36794565 / 36794577 | `…primary-screen-cell-line-info.csv` / `…readme.txt` | 46,849 / 6,198 | `c17174f48264fea0adb3eb4b2b1f2daf61b83999b0db6e4965338e3bd6a9fde2` / `f51cfdad9a1a54e5a92a3b8f88a94a62b04544348b869fcf9a5c71ae1357bce6` |
| PRISM 20Q2 secondary screen, multi-dose curve parameters (auc, ic50, ec50, with name, moa, target) | figshare file 36794595 (md5 `eb0c7ee3ccb9e480148c71fcdc97312e` matches) | `prism_20q2_secondary/…dose-response-curve-parameters.csv` | 290,170,269 | `2ac69a21f1d681fe7447689262b82ca6e3dc90bfef0bd96eb5479b96f424e43d` |
| secondary treatment info / cell-line info / readme (not used by the script except for documentation) | figshare 36794619 / 36794589 / 36794613 | in `prism_20q2_secondary/` | 4,284,816 / 84,730 / 8,046 | `f0ec000acda7c1a01ebae2aa0a2b5dba2821abb674f1fec7a363cdc60d8b379e` / `682ab554a9089833494b5b67549ccfcd27303c7d53f25e6a43099e066c924c82` / `652173e1050dc92a7005809545bfc2ce7e491a22af2af3ce0b62447e31d2e851` |
| CTRPv2 as an ORCESTRA/PharmacoGx PharmacoSet (third-party processing of the Broad CTRPv2 data; CC0) | Zenodo record 3747829 (`doi 10.5281/zenodo.3747829`, 2020-04-10); md5 `a6fae928ca706dc527131a0748c26406` matches the record | `ctrpv2_orcestra_zenodo3747829/CTRPv2.rds` | 43,112,368 | `38247b3d3a19c213efd846d704a39356239e0193e0d62933fbe56973f7e6e766` |
| Somatic mutations, Cell Model Passports (dated file `mutations_all_20250318`; a "latest" alias returned 403; I did not verify that 20250318 is the newest) | `https://cog.sanger.ac.uk/cmp/download/mutations_all_20250318.zip` | `passports_mutations_20250318/…zip` / `.csv` | 222,628,354 / 1,236,322,826 | `e3d4f8e4082d946d7c1a51cd012b4642edb7dff37b53504cebff370c075054a8` / `649954d09dcd4b8367d409c465dbd77afd862c9d48a5863aa439712832cf25bf` |
| DepMap 26Q3 model table (lineage, subtype, Sanger ID, RRID; the line identity bridge) | repo | `data/depmap_26q3/Model.csv` | 789,805 | `65eb1895800e71a963a3ab56e5d08c8d006cb0d9e7aa68f7e34a3810a2a3cbc7` |

**Hosts that could not be used (reported, not worked around):**
* DepMap portal `https://depmap.org/portal/download/api/downloads` returned HTTP 200 with an HTML page titled "DepMap — Verification" that loads a Cloudflare Turnstile challenge: an anti-bot gate, no file list. Not bypassed. Consequence: no DepMap-portal builds of PRISM (23Q2/24Q2) or of CTRP were obtained; the figshare 20Q2 PRISM release is used instead.
* NCI CTD2 data host `https://ctd2-data.nci.nih.gov/Public/Broad/CTRPv2.0_2015_ctd2_ExpandedDataset/…zip` answered HTTP 301 to `https://studycatalog.cancer.gov` (a 4,214-byte landing page): the official CTRPv2 zip is no longer served from there. Not a proxy block, but the official raw CTRPv2 files were NOT obtained; the PharmacoSet above is a third-party processing and is labelled as such.
* `https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/` returned HTTP 502 once (not retried; not needed).
* GDSC (cog.sanger.ac.uk), figshare, Zenodo, PyPI were reachable.

PRISM 20Q2 is the figshare re-release of the 19Q4 Repurposing data with DepMap annotations; I did not diff against 19Q4. The secondary screen contains several sub-screens (`screen_id`) per compound; each (compound, screen_id) is one **entry**.

## 4. Coverage (line membership and drug counts only; produced by `analyse_script coverage`, tables in `results/EXPLORATORY_atc_drug_sensitivity/coverage/`)
Thyroid lines are DepMap 26Q3 `OncotreeLineage == "Thyroid"` (26 models); ATC is `OncotreeSubtype == "Anaplastic Thyroid Cancer"` (13 models). Screen lines are bridged to DepMap `ModelID` by Sanger model ID (GDSC), `depmap_id` (PRISM) and Cellosaurus accession = DepMap `RRID` (CTRPv2). Subtype labels are DepMap's, not the screens'.

| screen | drug entries | distinct drug keys | lines | thyroid lines | ATC lines | heme lines (Myeloid/Lymphoid) |
|---|---:|---:|---:|---:|---:|---:|
| GDSC1 | 402 | 375 | 970 | 15 | 7 | 168 |
| GDSC2 | 295 | 285 | 969 | 15 | 7 | 168 |
| PRISM primary | 5,274 | 5,073 | 578 | 9 | 4 | 0 |
| PRISM secondary | 1,663 | 1,485 | 737 | 9 | 4 | 97 |
| CTRPv2 (PharmacoSet) | 544 | 544 | 887 (864 mapped) | 10 | 4 | 157 |

Thyroid lines per screen (DepMap subtype in brackets; Sanger model ID in GDSC):
* **GDSC1 and GDSC2 (15):** 8305C (ATC, SIDM00997), 8505C (ATC, SIDM00996), ASH-3 (ATC, SIDM00491), BHT-101 (ATC, SIDM00987), CAL-62 (ATC, SIDM00931), HTC-C3 (ATC, SIDM00496), KMH-2 (ATC, SIDM00619), B-CPAP (poorly differentiated, SIDM00992), IHH-4 (papillary, SIDM00600), K5 (papillary, SIDM00056; DepMap notes it is a GLAG-66 derivative), FTC-133 (follicular, SIDM00213), ML-1 (follicular, SIDM00442), RO82-W-1 (follicular, SIDM00218), TT2609-C02 (follicular, SIDM00418), TT (medullary, SIDM00484). Curves per line 317-380 (GDSC1), 154-280 (GDSC2; ML-1 and KMH-2 have 154, TT 169).
* **PRISM primary, PRISM secondary (9 each):** 8305C, 8505C, BHT-101, CAL-62 (ATC); B-CPAP, FTC-133, FTC-238, TT2609-C02, TT. Primary entries per line 5,252-5,274; secondary 1,335-1,527.
* **CTRPv2 (10):** the 9 PRISM lines plus ML-1; ATC 8305C, 8505C, BHT-101, CAL-62. Entries per line 364-460 of 544.
* ASH-3, HTC-C3, KMH-2, IHH-4, K5, RO82-W-1 are in GDSC only. MB-1, HOTHC, FTC-236 and the six CCLF_THYR models are in no screen.

Genotype of thyroid lines (Cell Model Passports somatic mutations; every call below carries `cancer_driver == t`; models not present in the file are "not profiled"): **BRAF p.V600E:** 8305C, 8505C, BHT-101, B-CPAP, HTC-C3, IHH-4, K5. **RAS hotspot:** CAL-62 KRAS p.G12R; ASH-3, KMH-2, TT2609-C02 NRAS p.Q61R. **Neither:** ML-1, FTC-133, RO82-W-1, TT, FTC-238. Not profiled: MB-1, FTC-236, HOTHC, CCLF lines. (File `EXPLORATORY_thyroid_line_genotype_flags.csv`; coding variants in `EXPLORATORY_thyroid_line_coding_variants_passports.csv`. TERT promoter and copy-number status are not in this file and are not used.) Pan-cancer in this file: 1,086 profiled models, 74 BRAF-V600, 195 RAS-hotspot, 9 EGFR-activating.

Drug-key overlap between families (distinct drug keys): GDSC 533 (GDSC1 or GDSC2), PRISM 5,076, CTRPv2 544; GDSC and PRISM 264; GDSC and CTRPv2 112; PRISM and CTRPv2 238; all three 102; **in at least two families: 410**. Only these 410 can ever be replicated leads.

## 5. Line sets (fixed by the rules above)
* **A (primary): ATC.** DepMap ATC lines present in the screen with a value for the drug. Per screen: GDSC 7, PRISM 4, CTRPv2 4.
* **T (secondary): all thyroid carcinoma** (all `Thyroid` lineage models present in the screen with a value; includes medullary TT, papillary, follicular, poorly differentiated). GDSC 15, PRISM 9, CTRPv2 10.
* **Background (both sets): all non-thyroid lines of that screen** (thyroid lines never enter the background, also for set A). Sensitivity background (rule R6): solid lines only (lineage not Myeloid/Lymphoid; lines unmapped to DepMap are dropped from this sensitivity).
* **Strata (descriptive only, no lead calls):** BRAF-V600 thyroid lines and RAS-hotspot thyroid lines (BRAF takes precedence if both), each against the non-thyroid background (min 3 lines), and BRAF-V600 against RAS-hotspot thyroid lines directly (exact permutation p both directions; min 3 per side). Expected sizes: GDSC BRAF 7 / RAS 4; PRISM and CTRPv2 BRAF 4 (8305C, 8505C, BHT-101, B-CPAP) / RAS 2 (CAL-62, TT2609-C02), so **RAS strata and the BRAF-vs-RAS comparison exist in GDSC only**.

## 6. Scores, entries, replicates (all fixed)
Sensitivity score s per (entry, line), **higher = more sensitive**:
| screen | s | entry |
|---|---|---|
| GDSC1, GDSC2 | −AUC | (dataset, DRUG_ID). Rule R2: if a drug has several MAX_CONC values (22 GDSC2 drugs do), only curves at the modal MAX_CONC are used (AUC is dose-range dependent) |
| PRISM secondary | −`auc` of the fitted curve | (broad_id, screen_id) |
| PRISM primary | −(log-fold-change viability at 2.5 uM) | treatment column (broad_id::2.5::screen) |
| CTRPv2 | +`aac_recomputed` (PharmacoGx area **above** the curve) | drugid. Rule R3: curves flagged `rm.by.conc.range` are dropped |
IC50 values are NOT used for selection (extrapolated outside the tested range and censored); they are used only in the sign gate. Rule R1 (replicates): several values for the same (entry, line) are averaged (GDSC has none by construction, per the repo's uniqueness check; PRISM and CTRPv2 have). Entries are never pooled across screens or across entries of different dose range.
**Sign gate S0** (data sanity, fixed): in each screen with IC50 values, the Spearman correlation across a fixed random sample of 20,000 (entry, line) cells between s and −log(IC50) must exceed 0.30, otherwise the screen is excluded and the sign is NOT flipped (a failure means the loader or documentation is wrong and must be fixed by the reviewer, not silently inverted). Not applicable to PRISM primary (no IC50); its sign rests on the positive-control gate.
Rule R4 (drug identity across screens): drug key = first 14 characters of the InChIKey when known (GDSC from `screened_compounds_rel_8.5_inchi.csv`, CTRPv2 from the PharmacoSet drug table; propagated to PRISM entries by normalised name), else the normalised drug name (lower case, parenthetical suffix and salt words removed, non-alphanumerics removed, a small alias table for MEK/BRAF inhibitors). Mis-matches are possible; the key table is written to the output for review. Drug-level calls use the family's **preferred entry**: GDSC2 over GDSC1; PRISM secondary over PRISM primary; within a screen the entry with the most foreground lines, then most background lines, then smallest entry id (outcome-independent).

## 7. Per-entry statistic and the selectivity call (fixed)
For each entry with at least `min_fg` foreground and 100 background lines having a value:
* **theta** = P(a random foreground line is more sensitive than a random background line) + 0.5 P(tie) (Mann-Whitney U / (n_fg n_bg)).
* **delta** = (median s of foreground − median s of background) / (1.4826 x MAD of background s); undefined (call fails) if MAD = 0.
* **p** = exact one-sided permutation p: the probability, over all equal-size line sets drawn from the pooled foreground and background lines, of a mid-rank sum at least as large as observed (exact by dynamic programming with ties; p is set to 1 when theta <= 0.5 because it cannot change any q below 0.5). The normal-approximation Mann-Whitney p is written as a cross-check only.
* **q** = Benjamini-Hochberg over all tested entries of that screen and line set (entries, not drugs: PRISM drugs may have several entries).
* **Selective** = q < 0.10 AND theta >= 0.80 AND delta >= 0.5 AND (rule R6) the same effect holds against the solid-only background at half strength (theta_solid >= 0.70 and delta_solid >= 0.25; q is not recomputed for the sensitivity).
* **min_fg:** ATC set 4 lines (so PRISM and CTRPv2 need all 4 ATC lines; GDSC 4 of 7); thyroid set max(6, ceil(0.5 x thyroid lines present in that screen)), i.e. 8 (GDSC), 6 (PRISM, CTRPv2). Drugs below the minimum are "not testable" in that screen and are listed. Rationale for 4: the smallest foreground for which the exact test can reach the BH threshold in screens of 300-5,000 tests (perfect separation of 4 lines among ~900 has p ~ 1e-10, whereas the normal approximation floor would be ~3e-4 and would make the screen powerless). This choice was made from the line counts of section 4, not from any response.
* Effect sizes are all rank-based or MAD-scaled so that AUC, log-fold-change and area-above-curve scales are comparable across screens. Threshold choices (theta 0.80, delta 0.5, q 0.10) are the preparer's, fixed here.
* **Random-set calibration (reported, not a gate):** per screen, 20 random non-thyroid foreground sets of 7 lines against the rest, same pipeline (exact p only for entries already meeting theta and delta, which is conservative); the number of selective calls should be near 0. A mean above 2 per screen is reported as a warning that the false-discovery control is not trustworthy for that screen (then its calls are labelled "uncalibrated").

## 8. Positive controls that must appear, and the uninformative rule (fixed)
Run for every screen on pan-cancer genotype contrasts (same statistic; foreground min 5 lines, background min 100; foreground and background restricted to lines profiled in the Passports mutation file; thyroid lines included):
* **BRAF inhibitors** (name keys: dabrafenib, vemurafenib, plx4720, encorafenib, gdc0879, sb590885; aliases such as PLX4032 and RG7204 map to vemurafenib, GSK2118436 to dabrafenib, LGX818 to encorafenib): foreground = BRAF p.V600 (E/K/D/R) lines, background = other profiled lines (includes RAS-mutant ones). **Pass** = median theta over the screen's BRAF-inhibitor entries >= 0.70 and the best entry p (normal approx.) < 1e-3.
* **MEK inhibitors** (trametinib, selumetinib/AZD6244, pd0325901, refametinib, binimetinib, cobimetinib, pd184352/CI-1040, tak733, azd8330): foreground = BRAF-V600 or RAS-hotspot (KRAS/NRAS/HRAS G12, G13, Q61) lines, background = other profiled lines. **Pass** = median theta >= 0.65 and best p < 1e-3.
* **EGFR inhibitors** (erlotinib, gefitinib, afatinib, dacomitinib, osimertinib, icotinib) vs EGFR-activating-mutation lines (L858R, L861Q, G719x, exon-19 deletions): reported, **not a gate** (only 6-9 mutant lines per screen).
* Entries available per screen (section 4 files): BRAF inhibitors 4 (GDSC1), 3 (GDSC2), 7 (PRISM primary), 8 (PRISM secondary), 4 (CTRPv2); MEK inhibitors 7, 5, 9, 12, 2; BRAF-V600 lines in the screens 66, 65, 41, 42, 50; RAS-hotspot 176, 177, 108, 127, 145.
* **Screen informative** = sign gate passed (or not applicable) AND BRAF gate passed AND MEK gate passed. A screen with no entry for a class is "untestable" and is NOT informative. Only informative screens contribute votes to a family. **Analysis uninformative** = fewer than two families (GDSC, PRISM, CTRPv2) with at least one informative screen: then no lead is declared (single-family selective drugs are still listed as unreplicable candidates, and the report says the method failed its controls).
* **Thyroid-specific positive control (descriptive, no gate):** BRAF-V600 thyroid lines against all other thyroid lines for the same inhibitors (exact permutation p; sizes as in section 5). Expectation: BRAF inhibitors higher in BRAF-V600 thyroid lines. Too small to gate.
Thresholds 0.70, 0.65, 1e-3 are the preparer's choices (sections 16); they were set from general knowledge that these genotype-drug links are strong in pan-cancer screens, not from these data.

## 9. Replication rule (fixed)
Independent **families**: GDSC (GDSC1 and GDSC2 are the same laboratory and lines, so they count once, GDSC2 preferred), PRISM (primary and secondary are the same screen, secondary preferred), CTRPv2 (a different assay and laboratory from GDSC; PRISM and CTRPv2 are both Broad but different assays and compound sets). Cell-line overlap among all three is large; they are independent in assay and laboratory, not in cell lines. The rule is applied separately to set A and set T:
* **LEAD_replicated:** selective (section 7) in >= 2 families.
* `selective_in_one_not_replicated`: selective in one family but tested in >= 2.
* `single_screen_unreplicable`: selective in a family and tested (informative, testable) in no other family. Such a drug is listed but cannot be called a lead; only 410 drug keys can be tested in two families.
Replication is requested only for the direction "thyroid more sensitive"; opposite-direction effects are not tested.

## 10. Target-class enrichment (fixed test)
Per family, using the family-preferred entry of each drug and the screen's own annotation: **axis targets** = gene-symbol tokens (GDSC `PUTATIVE_TARGET`; PRISM `target`; CTRPv2 `gene_symbol_of_protein_target`), comparable across families; **axis moa** = `PATHWAY_NAME` (GDSC), `moa` (PRISM), `target_or_activity_of_compound` (CTRPv2), screen-specific strings, not replicable across families. A class = a token carried by >= 5 distinct tested drugs of the family. Test: one-sided Mann-Whitney of the class drugs' theta against all other drugs' theta of the family; BH over classes within family/axis/set; enriched if q < 0.10. A target token is a **replicated enriched class** only if enriched in >= 2 families (axis targets only). Drugs in a class share structure and promiscuous multi-target annotation, so class tests are not independent; read them as descriptive. Done for set A and set T.

## 11. Join to the CRISPR-dependency track (rule fixed now; the other list is not edited or re-ranked here)
Dependency gene lists come from `results/EXPLORATORY_atc_dependencies/` (that track's own frozen outputs; gene column `symbol`): **D1** = genes with `passes_screen == True` in `primary_ATC_all_passing.csv` (the screening-tier ATC list; tiny, so reported as a list, no test); **D2** = all genes in `primary_ATC_top50_by_delta_no_filter.csv` (broader, descriptive, used for the single test below). For set T leads the reviewer names, at freeze, the dependency track's all-thyroid list (if produced; only a watch list file was seen by name) or states that none exists. Gene symbols are upper-cased and an `(Entrez)` suffix is stripped; no alias table (unmatched tokens are listed).
* **Concordant drug** = a drug (key) tested in >= 2 families with >= 1 annotated target token in D (union of annotation tokens over screens).
* **Rule J (the one test):** one-sided Fisher exact of concordance among LEAD_replicated drugs vs all other drugs tested in >= 2 families with an annotated target, for D2 only; reported with its 2x2 table; not decisive and not corrected beyond the two lists. With about 3 leads or fewer it will have almost no power and is then only a list.
* **Dependency-first table:** for every gene of D1 and D2 the drugs that target it in the screens with their family theta/q and status (including "no tested drug targets this gene"), whatever the outcome.
* Discordant cases (selective drug whose targets are not in D; D gene with tested drugs that are not selective) are listed, not interpreted. Drug-target annotations are the screens' and may be incomplete or wrong; a target match is not evidence of mechanism.
Command: `python3 -I scripts/EXPLORATORY_atc_drug_sensitivity_analyse.py join --leads … --family-calls … --target-table …/EXPLORATORY_drug_target_table.csv --dep-list <csv> --gene-col symbol [--keep-col passes_screen] --out <csv>`.

## 12. Power (computed on synthetic data only; `results/EXPLORATORY_atc_drug_sensitivity/power/EXPLORATORY_power_simulation_synthetic.csv`, 300 simulations per cell, Monte-Carlo SE about 0.03)
Model: normal responses, 800 background lines, foreground shifted so that the true probability of superiority is theta; approximate BH threshold p <= 0.10 k / N for N tests of which k are truly selective; power = P(p below threshold and observed theta >= 0.80 and delta >= 0.5).
| foreground lines | true theta | all lines respond | only 60% of lines respond | note |
|---|---|---|---|---|
| 4 (PRISM, CTRPv2 ATC) | 0.80 | 0.15-0.46 | 0.05-0.19 | N 1,500-300 tests, k 10-30 |
| 4 | 0.90 | 0.56-0.84 | 0.12-0.30 | |
| 4 | 0.95 | 0.81-0.96 | 0.21-0.39 | |
| 7 (GDSC ATC) | 0.80 | 0.39-0.55 | 0.07-0.13 | |
| 7 | 0.90 | 0.85-0.94 | 0.22-0.33 | |
| 7 | 0.95 | 0.98-1.00 | 0.36-0.45 | |
| 15 (GDSC all thyroid) | 0.80 / 0.90 / 0.95 | 0.53 / 0.99 / 1.00 | 0.05 / 0.29 / 0.40 | |
Reading: the design can detect **strong, uniform** effects (true theta >= 0.9, every ATC line responding) and almost nothing weaker; effects restricted to a genetic subset of the lines (a BRAF- or RAS-defined subgroup is the realistic case in ATC) fall to 5-45% power. A replicated lead needs two families to call it, so even for true theta 0.9 and fully uniform response the chance of a lead is roughly 0.5-0.8 (product of the GDSC power and a 4-line family power), and about 0.06-0.25 for true theta 0.8. **A null result is therefore weak evidence of absence, and the lead list is expected to be short and biased toward strong pan-ATC effects.** The false-positive side: BH q < 0.10 allows about 1 false call per 10 in each screen; the replication rule and the thresholds reduce but do not remove that, and the cell-line overlap among families (shared lines, correlated drugs) makes false calls correlated.

## 13. Multiplicity
BH within (screen, line set) across entries; no correction across the five screens, the two line sets or the strata (those are separate pre-declared analyses; the set-A result is the primary, set T is secondary); replication across families is the multiplicity control for leads. Class enrichment: BH per family/axis/set. Strata and BRAF-vs-RAS: exact p listed, no q, no leads. Positive controls are gates, not tests of hypotheses.

## 14. Fixed reporting list (written whatever the outcome)
1. Coverage table (section 4) and the sign-gate and positive-control tables per screen (the pan-cancer table of every control entry with theta, delta, p), and the thyroid-descriptive control table.
2. Per screen and set: number of tests, number selective, calibration counts; the full per-entry table.
3. Family-level table of every drug (theta, delta, q, selective) and the lead table with its status tags; the top 25 per family and set by q then theta; all leads.
4. Drugs on the fixed **watch list** whatever their result (names only; no claim attached): dabrafenib, vemurafenib, encorafenib, trametinib, selumetinib, binimetinib, cobimetinib, sorafenib, lenvatinib, cabozantinib, vandetanib, palbociclib, ribociclib, abemaciclib, alpelisib, everolimus, temsirolimus, bortezomib, panobinostat, vorinostat, paclitaxel, docetaxel, doxorubicin, selpercatinib, pralsetinib, larotrectinib, entrectinib, crizotinib (those not in a screen are reported as absent; the repo notes already record that lenvatinib, vandetanib, vemurafenib, selpercatinib, pralsetinib, larotrectinib, entrectinib and everolimus are not in GDSC).
5. All enriched classes (q < 0.10) and the 10 lowest-p classes per family/axis/set.
6. Strata tables (BRAF vs non-thyroid, RAS vs non-thyroid, BRAF vs RAS), top 15 by theta in each, with the stratum sizes printed next to every number.
7. The join outputs (section 11), including the empty cases.
8. The summary JSON (config, gates, informative families, uninformative flag), input hashes.
Nothing is added to or removed from a list after outcomes exist; any further analysis is labelled post hoc.

## 15. What will NOT be claimed
* No clinical, therapeutic, dosing or "this drug works in ATC patients" claim; cell-line viability in 2D culture (72-120 h) differs from tumours, and ATC is represented by 7 (GDSC) or 4 (PRISM, CTRPv2) lines, none of which is a patient.
* A lead is a screen-level association between thyroid-line identity and sensitivity, not thyroid-specific mechanism: ATC lines are fast-growing, dedifferentiated, mostly TP53-mutant (per the dependency track's pre-registration, not tested here) and may be sensitive to a drug for generic reasons shared with other dedifferentiated or highly proliferative lines; no adjustment for lineage composition, doubling time or TP53 is made (only the solid-vs-all background sensitivity).
* No claim that a target match with the dependency list shows mechanism; no claim from set T about ATC; no claim about BRAF- vs RAS-specific drugs beyond descriptive exact p in GDSC (4-7 lines per arm).
* No claim of absence from a non-selective result (section 12), and none about drugs only tested in one family beyond "unreplicated".
* CTRPv2 here is a third-party processing; PRISM 20Q2 is not the newest PRISM release (portal builds were not reachable). Results are conditional on these builds.

## 16. Choices by the preparer (flag for review)
1. **Primary statistic** = theta (probability of superiority) with delta (robust median difference) and an exact permutation p, instead of "difference in AUC or log IC50", to make drugs and screens comparable and to avoid IC50 censoring. Thresholds theta >= 0.80, delta >= 0.5, q < 0.10 are mine; no sensitivity to them is pre-computed.
2. **Background = all non-thyroid lines** including haematological ones, with a solid-only sensitivity rule (R6: half-strength, theta_solid >= 0.70, delta_solid >= 0.25) that is itself a choice. Haematological lines are generally more sensitive to cytotoxic drugs, which makes the all-lines background more sensitive and biases against calling thyroid selective for cytotoxics; the solid-only rule can only remove calls, never add them.
3. **Minimum n** = 4 ATC lines (all lines available in PRISM and CTRPv2; 4 of 7 in GDSC), thyroid max(6, half); 100 background lines. For n = 4 only drugs separating all or nearly all ATC lines can pass.
4. **GDSC1 and GDSC2 counted as one family**, and PRISM primary and secondary as one family (preferred entries), so replication needs two of three laboratories/assays, not two sub-screens; whether PRISM and CTRPv2 (both Broad) are independent enough is arguable.
5. **Positive controls and gate thresholds** (0.70 / 0.65 / 1e-3), the drug name lists, using pan-cancer BRAF-V600 and MAPK-mutant lines (dominated by melanoma, colorectal) rather than the thyroid lines; the gate vetoes screens, so a mis-specified gate can remove a valid screen. CTRPv2 has only 2 MEK-inhibitor entries.
6. **Genotype source** = Cell Model Passports mutation file dated 2025-03-18 (not DepMap 26Q3 calls, whose portal download was blocked); hotspot regexes (BRAF V600E/K/D/R; KRAS/NRAS/HRAS G12/G13/Q61); K5 (GLAG-66 derivative per DepMap) is kept as papillary.
7. **Drug identity** by InChIKey first block (GDSC, CTRPv2) or normalised name (PRISM); salt-stripping and aliases are coarse; 410 cross-family drugs is a lower bound if matching is too strict, and a risk of false merging if too loose (key table output for review).
8. **Entry selection** per family (preferred screen, then most lines) and **modal MAX_CONC** per GDSC drug (R2), **CTRPv2 `rm.by.conc.range` curves dropped** (R3; I did not inspect how many), AUC-type metrics only.
9. **CTRP score = `aac_recomputed`** (PharmacoGx recomputation, higher = more sensitive) rather than the published AUC; the sign is enforced only by gate S0. **PRISM primary** is a single dose log-fold-change and is the least informative screen (no sign gate).
10. Calibration, strata and class-enrichment designs (min 5 drugs, Mann-Whitney on theta) are mine.
11. The two dependency lists D1 and D2 and the Fisher test (section 11) are mine; the reviewer should confirm the file names and columns and the thyroid-wide list.
12. EGFR control not gated (few mutant lines); no TP53- or lineage-matched background.
13. The dependency track used DepMap 24Q4; this track uses DepMap 26Q3 only for line identity. Line sets are matched by DepMap ModelID semantics, but the two tracks have different line availability (CRISPR: 11 thyroid models; drug screens: up to 15), so the same biology is not tested on the same lines.

## 17. Files and hashes (new, untracked at preparation)
| file | sha256 |
|---|---|
| `scripts/EXPLORATORY_atc_drug_sensitivity_analyse.py` | `d7e86abaa1a9276992abe8442661fe9691371803e048f2768fd4556ec3a7a4f9` |
| `results/EXPLORATORY_atc_drug_sensitivity/coverage/EXPLORATORY_screen_coverage_summary.csv` | `12ba1efeeae61d9e2e491d5bef0d9cf2a1225a9a7c2a74ce5655f0ab75f7e713` |
| `results/EXPLORATORY_atc_drug_sensitivity/coverage/EXPLORATORY_thyroid_lines_by_screen_n_entries.csv` | `11c4aa7a154352ee3744901b1a306bf15c014e62e467733a827e185cb1e8735d` |
| `results/EXPLORATORY_atc_drug_sensitivity/coverage/EXPLORATORY_thyroid_lines_long.csv` | `2eafc1ec94349f73a5b23628500be17917b97524824b005944608abae61468b8` |
| `results/EXPLORATORY_atc_drug_sensitivity/coverage/EXPLORATORY_thyroid_line_genotype_flags.csv` | `0319d5616fdea7d617f41fec5152d6bdcb6e11965d66a1d13e36fe8f4d2a41e3` |
| `results/EXPLORATORY_atc_drug_sensitivity/coverage/EXPLORATORY_thyroid_line_coding_variants_passports.csv` | `859de9081addd0bf3c1e90e2e25f829de7287b968965af10f84214393e3c1494` |
| `results/EXPLORATORY_atc_drug_sensitivity/coverage/EXPLORATORY_positive_control_group_sizes.csv` | `5383107def64fe2743af8e7b65527b6bfef9f97b3a11151ac47a01ab60d52289` |
| `results/EXPLORATORY_atc_drug_sensitivity/coverage/EXPLORATORY_coverage_extra.json` | `c733fc315379df9e26996ce90035a4b5ed4718fba9c4c19d00eea175bd6443ea` |
| `results/EXPLORATORY_atc_drug_sensitivity/power/EXPLORATORY_power_simulation_synthetic.csv` | `746c10395e67cc314dd8191d5a0f9f35c2b4c1736f0c15848f92b464fbe85d80` |
The reviewer re-hashes the script at freeze; any edit after freezing voids the freeze.
Reproduce / run (after freezing; `analyse` refuses otherwise):
`python3 -I scripts/EXPLORATORY_atc_drug_sensitivity_analyse.py --selftest` (synthetic, about 30 s; passes at preparation: 21 checks);
`python3 -I scripts/EXPLORATORY_atc_drug_sensitivity_analyse.py power` (synthetic);
`<python with rdata and scipy> -I scripts/EXPLORATORY_atc_drug_sensitivity_analyse.py coverage` (needs the `rdata` package to read the CTRPv2 `.rds`; membership only);
`<same python> -I scripts/EXPLORATORY_atc_drug_sensitivity_analyse.py analyse` (the real analysis; seed 20261230; outputs in `results/EXPLORATORY_atc_drug_sensitivity/`).
Software used at preparation: pandas 3.0.5, scipy 1.18.1 (system Python 3), rdata 1.1.0 (scratchpad venv, Python 3.13; not part of the record).
