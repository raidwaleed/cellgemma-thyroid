# cellgemma-thyroid

> **Status: PRIVATE RESEARCH REPOSITORY (No license chosen yet; strictly non-clinical computational biology).**
> **AI assistants and collaborators: read [`CONTEXT.md`](CONTEXT.md) first** for frozen-file hashes, honesty rules, and safety constraints.

---

## 1. Primary Publishable Core — Paper #1 (Locked Pre-Registered External Audit)

Our primary, pre-registered study ([`notes/PREREGISTRATION.md`](notes/PREREGISTRATION.md), committed prior to Step 4 in `d9698d1` and verified unchanged via `FROZEN_SHA256SUMS.txt` `10/10 OK`) tests whether Google DeepMind's **CellGemma** (`google/cellgemma-e4b`, native bf16) predicts 72-hour GDSC2 drug sensitivity (AUC) across **13 unseen thyroid cancer cell lines × 142 drugs** using a frozen transcriptional death-minus-proliferation score (**S1**).

- **Main Pre-Registered Result (Clean Null):** Mean per-line Spearman correlation is **`T = −0.013`** (`p = 0.399`, `8/13` lines negative — success rule not met), whereas the zero-model non-thyroid drug-potency baseline (**B1**) achieves **`ρ = +0.79`** (`13/13` lines), and `partial(S1, AUC | B1) = +0.018`.
- **Exploratory Follow-Ups Explaining Why (Included in Paper #1):** A separately pre-registered A549 bulk-vs-single-cell input-shift test (`720` generations) and a **45-line × 39-drug real Tahoe-100M × GDSC2 ceiling analysis (`2,196` measured DE profiles)** show that 24-hour transcriptional responses themselves do not predict personalized 72-hour viability under strict 2D unseen-line-and-drug cross-validation (`ρ = +0.020, p = 0.444` across linear and 4 nonlinear model families), while single-gene pathway/antigen induction (`HLA-A`, `B2M`, `GPNMB`) does transfer when inputs are assay-matched.
- **Manuscript Draft & Results:** [`notes/PAPER_DRAFT.md`](notes/PAPER_DRAFT.md) ([PDF](notes/PAPER1_CELLGEMMA_THYROID_BENCHMARK.pdf)), [`results/step4_full142/ANALYSIS.md`](results/step4_full142/ANALYSIS.md), [`results/EXPLORATORY_tahoe_gdsc2_ceiling/ANALYSIS.md`](results/EXPLORATORY_tahoe_gdsc2_ceiling/ANALYSIS.md).

---

## 2. Separate Exploratory Hypothesis-Generation Arc — Studies #2–#5 (Paper #2 Draft)

Everything added after Study #1 ([`notes/PAPER2_HUMAN_THYROID_FOUNDATION_MODELS.md`](notes/PAPER2_HUMAN_THYROID_FOUNDATION_MODELS.md), `results/STUDY2_*`, `results/EXPLORATORY_study2b_*` through `results/EXPLORATORY_study5_*`) is an **exploratory, hypothesis-generating computational modeling arc** applying AlphaGenome 2 (`v2.1.0`, zero ML models trained on outputs, strict target-gene masking) and CellGemma (`814` bf16 generations) to public human thyroid cancer datasets (GEO `GSE193581`, `GSE148673`, `GSE33630`, `GSE65144`, `GSE76039`, `GSE250521`; TCGA-THCA; MSKCC; GATCI 2024; PCAWG; HPA v25; Tahoe-100M).

**Important methodological boundaries for Studies #2–#5:**
1. **No new wet-lab or clinical experiments were performed.** All surface targets (`TPBG`/`5T4`, `LY6K`, `CD276`), drug-sequencing profiles (`Palbociclib`, `Dabrafenib`, `Decitabine`, `Trametinib`, `HDACi`), and regulatory mechanisms are **unvalidated computational hypotheses** derived from model outputs and public datasets.
2. **Study #2 timestamp limitation:** Although `notes/PREREG_ALPHAGENOME2.md` was drafted and SHA-256 hashed locally prior to running Study #2, it was committed to git in the same commit as the Study #2 outputs (`e378163`), so an independent reader cannot verify from git history that the plan preceded the results; Study #2 should therefore be interpreted with exploratory caution alongside Studies #2B–#5.
3. **High exploratory multiplicity:** Studies #2B–#5 scanned thousands of surface proteins (`2,770`), 2-antigen logic gates (`1,455`), and non-coding variants (`25,500+`) post-hoc without a locked protocol, carrying elevated false-positive risk until tested under a future independently pre-registered protocol or prospective bench experiments ([`notes/WETLAB_COLLABORATOR_PACK.md`](notes/WETLAB_COLLABORATOR_PACK.md)).

---

## 3. Quick Verification & Reproduction

```bash
# 1. Install core Python dependencies (Python 3.12+)
pip install -r requirements.txt

# 2. Verify Study #1 frozen files (must be 10/10 OK)
sha256sum -c FROZEN_SHA256SUMS.txt

# 3. Run automated CPU unit tests (48 tests across Studies #1–#5)
pytest tests/test_EXPLORATORY_*.py tests/test_STUDY2_*.py -v

# 4. Re-score Study #1 raw model outputs with the frozen scorer
python scripts/score_cellgemma_outputs.py results/tierA_runpod/cellgemma_raw_outputs.csv results/my_scores
```

- **Cache directory:** Exploratory scripts read/write large downloaded caches to `$CELLGEMMA_CACHE_DIR` (defaulting to `<repo>/.cache`).
- **Data provenance & upstream licenses:** See [`notes/DATA_PROVENANCE.md`](notes/DATA_PROVENANCE.md) (including DepMap, GDSC, GEO, TCGA, HPA, UniProt, Tahoe-100M, and AlphaGenome non-commercial terms). Large model weights and raw expression matrices are excluded from git (`CONTEXT.md` §10).
- **License:** No repository license has been chosen yet; this repository remains **PRIVATE**.
