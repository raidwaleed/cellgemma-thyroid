# EXPLORATORY feasibility note: TxGemma and AlphaGenome 2 as separate future directions

**Written:** 3 December 2026 (Asia/Makassar, UTC+8).
**Status:** EXPLORATORY background / feasibility research only. **No new model has been run, no money spent, and
nothing here alters `notes/PREREGISTRATION.md` or `notes/PREREG_INPUT_SHIFT.md`.**
**Scope reminder:** This is methods research on laboratory cell lines and public genomic data. Nothing here is a claim
about diagnosing or treating any disease or any person.

---

## 1. TxGemma (`arXiv:2504.06196`, Mar–Apr 2025) — direct drug-sensitivity check

### What we verified directly from the paper (`https://arxiv.org/html/2504.06196v1`)
- **Architecture & access:** Built on Gemma 2 (`2B`, `9B`, `27B` `-predict` and `9B`/`27B` `-chat`). Weights on
  Hugging Face (`google/txgemma-*`) are **gated** (returned HTTP 401 without authentication; require accepting Health AI
  Developer Foundations terms and an HF token).
- **How TxGemma represents a cell line (Table S.6):** Plain English text only — e.g.,
  `"NU-1, stomach cell sourced from cancer"` — paired with a drug SMILES string. Unlike CellGemma, **TxGemma does not
  take a gene-expression vector as input.**
- **Critical finding on GDSC1 / GDSC2 training overlap (Tables S.3, S.5, S.16 vs. Table S.18):**
  - The **unpublished full-paper checkpoints** (Table S.3 / S.16) WERE trained on TDC `GDSC1` (124,117 train / 17,731
    val / 35,462 test, **random split**) and `GDSC2` (64,892 train / 9,270 val / 18,541 test, **random split**),
    reporting PCC `0.892` (GDSC1) and `0.912` (GDSC2) for `TxGemma-27B-Predict` (and `0.545` / `0.539` for
    `TxGemma-9B-Predict`). Note that a random split puts the same drugs and cell lines in both train and test, where a
    drug-potency baseline alone is already strong (our thyroid GDSC2 baseline `B1` reaches mean Spearman `ρ ≈ 0.79`).
  - The **open released Hugging Face checkpoints** (Table S.18, *"models trained only on datasets with commercial
    licenses"*) **EXCLUDE both `GDSC1` and `GDSC2`** (and `DisGeNET`) because of non-commercial data licenses. They
    still include `DrugComb` (five drug-synergy MAE tasks on cancer cell lines: Bliss, CSS, HSA, Loewe, ZIP).

### Consequence for a separate exploratory study
1. **No direct TDC-GDSC fine-tuning leakage in the open weights** — good news if you ever want an external test on
   GDSC2 thyroid lines (though base Gemma-2 pretraining contamination on public drug/cell-line names still has to be
   checked, and `DrugComb` cell-line/drug pairs are present in Table S.18).
2. **Zero-shot out-of-the-box warning:** Because `GDSC1` and `GDSC2` were dropped from the released weights, the open
   checkpoints were *not* fine-tuned on the GDSC single-drug sensitivity prompt template. Testing them requires choosing
   between:
   - **Option A (zero-shot / few-shot on non-thyroid examples):** Check whether `TxGemma-Predict` can output valid
     sensitivity scores using few-shot examples drawn strictly from *non-thyroid* GDSC2 lines.
   - **Option B (LoRA fine-tuning, as in public pipelines such as `KatynaSada/TxGemma_DRP`):** Fine-tune
     `txgemma-2b-predict` or `9b-predict` strictly on **non-thyroid GDSC2 lines**, then test **cancer-blind** on our
     13 held-out thyroid lines across the same 142 drugs, and require it to beat the simple drug-potency baseline `B1`
     (`ρ ≈ 0.79`) and show non-zero within-drug across-line accuracy (Secondary 1).
3. **Why a simple baseline matters even more here:** Because TxGemma only sees a short text label for each cell line
   (no RNA-seq expression), on unseen thyroid lines it can mostly rely on the drug SMILES (similar to `B1`) plus any
   prior knowledge in Gemma-2 about the line's name/subtype. Any study plan should therefore pre-register **partial
   correlation controlling for `B1`** and **within-drug across-line rank correlation** as mandatory checks.

### Feasibility summary (separate future project, NOT started)
- **Data already in hand:** Our 13 thyroid lines × 142 GDSC2 drugs + non-thyroid GDSC2 lines (once raw GDSC2 8.5 CSV is
  re-fetched per `notes/DATA_PROVENANCE.md`).
- **Needs before starting:** (1) Finish PRE-REGISTRATION III first; (2) Raidh accepts HF terms for `google/txgemma-*`;
  (3) Write a new, separate pre-registration (`notes/PREREG_TXGEMMA.md`) and approve any GPU budget (2B/9B LoRA or
  inference is small, likely a few dollars on Runpod or free Kaggle 2×T4, estimate only — not measured).

---

## 2. AlphaGenome 2 (`bioRxiv 10.64898/2026.11.11.765857v1`, 11 Nov 2026) — regulatory DNA mutations

### What we verified directly from primary sources
- **Sources checked:** DeepMind blog (`https://deepmind.google/blog/alphagenome-2-deciphering-how-cells-read-dna-to-better-understand-disease/`),
  official client repo (`https://github.com/google-deepmind/alphagenome`), and bioRxiv preprint abstract/text
  (`10.64898/2026.11.11.765857v1`).
- **What it does:** Takes a **1 Mb DNA sequence** + a **condition** (reference tissue/cell-type ontology ID such as
  GTEx/ENCODE tissues, OR an embedding inferred on the fly from a user's **single-cell RNA-seq** cohort via a frozen
  cell encoder trained on >100M human scRNA-seq profiles) and predicts base-resolution genomic tracks (expression,
  splicing, chromatin accessibility, histone marks, DNA methylation) and **non-coding variant effects**.
- **Access & terms (`google-deepmind/alphagenome` README):**
  - Python package `pip install alphagenome`, using `alphagenome.models.v2.dna_client`.
  - **Free API key for non-commercial research** (live predictions rate-limited to small-scale analyses; precomputed
    AlphaGenome Atlas lookups for 9B single-nucleotide variants support higher rates).
  - Weights are **not** publicly downloadable; commercial use is separate (Google Cloud preview).
  - Terms forbid using outputs to train other ML models and explicitly exclude clinical/diagnostic use.
- **What it does NOT do:** It takes DNA sequence changes, **not drug molecules (SMILES)**. It cannot predict whether a
  drug kills a thyroid cancer cell line.

### Consequence for a separate exploratory study
AlphaGenome 2 asks a **different scientific question** from CellGemma: instead of *"how does a cell respond to a drug?"*,
it asks *"how does a specific DNA mutation change gene regulation in a specific cell type?"*

A clean, completely free (`$0` API for non-commercial research), separate methods study in thyroid cancer could ask:
- **Candidate question (non-coding regulatory variants in thyroid cancer):**
  1. **Known positive controls (*TERT* promoter hotspots C228T / C250T):** *TERT* promoter mutations are iconic drivers
     of aggressive thyroid cancers (including anaplastic and poorly differentiated thyroid carcinoma — 7 of our 13
     DepMap lines are Anaplastic or Poorly Differentiated Thyroid Cancer: `8305C`, `8505C`, `ASH-3`, `B-CPAP`,
     `BHT-101`, `CAL-62`, `HTC-C3`). Scoring all single-base substitutions across the *TERT* promoter in AlphaGenome 2
     conditioned on a **thyroid reference condition** (e.g. GTEx thyroid if present in the AG2 reference catalog, checked
     at Gate 0) vs. non-thyroid tissues checks whether AG2 recovers C228T/C250T specificity and effect direction.
     *(Note: an external blog test on myeloid/cancer loci on 12 Nov 2026 already noted TERT hotspots ranked 2nd, 3rd, and
     10th of 600 in their check; verify novelty carefully before committing to a paper!)*
  2. **Thyroid GWAS / eQTL or DepMap somatic non-coding variants:** Compare AlphaGenome 2's predicted expression direction
     in thyroid tissue (and/or public thyroid scRNA-seq conditioned states) against measured thyroid eQTLs (GTEx Thyroid)
     or measured DepMap thyroid-line *TERT* / target-gene RNA expression (checking whether DepMap somatic mutation calls
     cover the non-coding promoter regions of our 13 lines — note whole-exome sequencing often misses deep non-coding
     enhancers, though *TERT* promoter coverage varies by capture kit).
- **Important limitation parallel to CellGemma:** AlphaGenome 2's custom expression conditioning uses a **single-cell**
  RNA-seq encoder, not bulk DepMap RNA-seq — so if you condition on custom thyroid cancer states, you would need a public
  human thyroid cancer scRNA-seq dataset (e.g. from CZ CELLxGENE / GEO), not DepMap bulk TPM.

### Feasibility summary (separate future project, NOT started)
- **Cost:** `$0` compute (free non-commercial AlphaGenome API key from DeepMind; runs on CPU via `pip install alphagenome`).
- **Needs before starting:** (1) Finish PRE-REGISTRATION III first; (2) Decide if you want to explore a non-coding DNA
  question at all; (3) Obtain a free non-commercial AlphaGenome API key (never committed to git) and run a Gate-0 check
  listing which thyroid reference conditions exist in `alphagenome.models.v2`.
