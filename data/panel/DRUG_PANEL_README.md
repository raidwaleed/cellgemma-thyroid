# drug_panel.csv: data dictionary and provenance (built 2 Dec 2026, Asia/Makassar)

File: `/workspace/cellgemma-thyroid/drug_panel.csv` (158 drugs; copy in `run_bundle/`).
Built by `scripts/step2a`..`step2f` (all reproducible, seed 20261202). **No GDSC response value (LN_IC50, AUC, Z_SCORE, RMSE) for the 13 lines was read**:
step2a loads only `DATASET, SANGER_MODEL_ID, DRUG_ID, DRUG_NAME, PUTATIVE_TARGET, PATHWAY_NAME, MIN_CONC, MAX_CONC` via `usecols`.

## Selection rule (fixed before looking at any response)
1. Lines = the 13 thyroid lines with GDSC8.5 curves AND a 26Q3 DepMap expression profile (SANGER_MODEL_ID match): 8305C, 8505C, ASH-3, B-CPAP, BHT-101, CAL-62, FTC-133, HTC-C3, IHH-4, ML-1, RO82-W-1, TT, TT2609-C02 (K5 and KMH-2 have no 26Q3 expression).
2. Candidate = GDSC2 drug with a fitted curve on >=11/13 lines, or a GDSC1 drug with >=12/13 whose name is absent from GDSC2 candidates (one DRUG_ID per normalised name; GDSC2 preferred, then more lines). GDSC1 "combo" assay entries dropped. 478 candidates.
3. SMILES resolved from PubChem (free PUG REST, no key): GDSC 8.5 `screened_compounds_rel_8.5_inchi.csv` InChIKey -> PubChem compound; fallback by name/synonym. 379/478 resolved (99 unresolved are mostly proprietary/internal codes, e.g. `AZD7969`, `JAK1_8709`, `N30652-18-1`). Largest fragment kept (salts stripped), RDKit canonical isomeric SMILES.
   Hygiene (precaution from the official Space's validator in `engine.py`): 6<=heavy atoms<=120, SMILES length<=200, allowed characters only. Removes e.g. cisplatin (1 heavy atom) and temsirolimus (long SMILES). 374 remain.
   All 158 panel entries were resolved via InChIKey (none by name only).
4. Stratified selection over 11 mechanism groups (caps in `scripts/step2f_select_panel.py`; GDSC `PATHWAY_NAME` mapped to groups), must-include list first, then round-robin across seen tiers (unseen -> single-cell-seen -> L1000-only), preference GDSC2 then full coverage then seeded shuffle. Entries whose only evidence of "seen" is a name match were not selected unless on the must-include list (1 such: Buparlisib).
5. `run_order` is a round-robin across mechanism groups, so ANY prefix (tier A = 1-50, B = 51-100, C = 101-158) is approximately pathway-stratified.

Not in GDSC (checked by name): lenvatinib, vandetanib, vemurafenib, sunitinib, regorafenib, selpercatinib, pralsetinib, larotrectinib, entrectinib, everolimus, abemaciclib. Cabozantinib, pazopanib, ponatinib are GDSC1-only (included, flagged GDSC1). Sorafenib, axitinib, dasatinib, dabrafenib, trametinib, selumetinib are GDSC2.

## Columns
run_order, run_tier; gdsc_drug_id, drug_name, gdsc_dataset (GDSC1/GDSC2), n_lines_with_curve (of 13); gdsc_pathway, pathway_group, gdsc_putative_target; smiles (prompt text), smiles_source, pubchem_query, pubchem_cid, pubchem_inchikey, formula, mol_weight, heavy_atoms;
seen_tier, seen_tahoe, seen_l1000, seen_sciplex3, seen_emeraldbay (always `not_checkable`); thyroid_relevant_must_include;
conc_uM_primary (5), conc_uM_secondary (0.5), gdsc_min_conc_uM, gdsc_max_conc_uM, n_distinct_max_conc, primary_conc_within_gdsc_range; chembl_id, gdsc_inchikey.

## Seen/unseen flags: what they mean and do not mean
Flags test whether the compound appears (same InChIKey connectivity block, or PubChem CID for Tahoe) in the PUBLIC versions of: Tahoe-100M `drug_metadata.parquet` (379 drugs; HF `tahoebio/Tahoe-100M`), LINCS L1000 `trt_cp` in `GSE92742_Broad_LINCS_pert_info` + `GSE70138_Broad_LINCS_pert_info` (20,547 names), sci-Plex 3 `GSM4150378_sciPlex3_A549_MCF7_K562_hashTable_metadata` (188 compounds).
- `seen_singlecell(Tahoe/sciPlex3)` 55; `seen_L1000_only` 57; `unseen_in_checked_sources` 45; `ambiguous_name_only` 1.
- EmeraldBay (also a training source per the model card) has no public compound list that I could find: **"unseen" means "not found in Tahoe/L1000/sci-Plex 3", not "never seen".** CellGemma may also have seen the compound inside its training prompts via other fields or the 2 pre-training corpora. Treat seen/unseen as an imperfect covariate.
- Tahoe-100M contains no thyroid line (`cell_line_metadata.parquet`: 102 distinct names, 15 organs, no thyroid); every thyroid line is therefore an unseen cell line for the Tahoe decoder/prompt regime.
- Training used dose levels: Tahoe 0.05/0.5/5 uM (read from `sample_metadata.parquet`); L1000 doses not checked.

## Concentration (pre-registered): fixed 5 uM for every drug (secondary 0.5 uM)
- 5 uM is the top Tahoe dose (so in-distribution), maximises expected signal over the model's training range, and lies inside the GDSC screening range for 130/158 drugs (max conc median 10 uM; 28 drugs have GDSC max conc < 5 uM; none has min conc > 5 uM).
- A single fixed dose was chosen over "GDSC max conc" deliberately: GDSC picks each drug's top concentration from its expected potency, so using it as the model's dose would leak potency information into the prediction and inflate any agreement.
- 0.5 uM is the dose in the model card / Space default and is inside the GDSC range for 153/158; use as a dose-sensitivity run.
- `gdsc_max_conc_uM` is kept as a covariate for the step-4 range-matched sensitivity analysis.
