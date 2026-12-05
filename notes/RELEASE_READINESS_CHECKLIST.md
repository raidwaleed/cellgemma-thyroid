# Release, Preprint & Licensing Readiness Checklist

> **STATUS: PRIVATE — ZERO ITEMS PUBLISHED OR RELEASED.**
> Per project safety rules, the repository (`raidwaleed/cellgemma-thyroid`) remains **PRIVATE**, no `LICENSE` file has been added, and no manuscripts or posts have been submitted. **Recommendation:** make **Paper #1** (`notes/PAPER_DRAFT.md`, the independently pre-registered external audit) the primary publishable focus, keep **Paper #2** framed strictly as exploratory computational hypotheses, and pause new scans until 1–2 focal claims have a locked independent protocol or bench test.

---

## 1. Automated Pre-Release Hygiene Audit (Updated 5 Dec 2026, WITA)

| Gate | Status | Evidence |
|---|---|---|
| Study #1 Frozen Checksums (`FROZEN_SHA256SUMS.txt`) | **PASS (`10/10 OK`)** | Independently pre-registered (`d9698d1` prior to `3a99d5a`); zero files altered |
| Study #2 Local Plan Hash (`notes/STUDY2_PREREG_SHA256.txt`) | **CAVEATED (`1/1 OK`, Joint Commit)** | Locally hashed before execution, **but committed jointly with results in `e378163` (01:29 WITA)** — treat as exploratory, not independently verifiable pre-registration |
| Automated CPU Unit Test Suite (`pytest`) | **PASS (`48/48`)** | Covers Studies #1, #2, #2B, #3A–3D, #4A–4B, #5 |
| Reviewer #2 Red-Team Audit (`notes/PAPER2_REDTEAM_AUDIT.md`) | **PASS** | Per-table BH-FDR verified; `GATCI` deduplicated (`n = 113`); study-wide multiplicity explicitly warned in Paper #2 |
| Leak & Portability Hygiene (`AIza`, `rpa_`, `treg_live_`, `X-Amz-`, balances, `/home/`) | **PASS (`0` leaks / `0` hardcoded paths)** | `132` third-party presigned S3 URLs redacted; Runpod account balances redacted; all `19` scripts + fetch manifest use `$CELLGEMMA_CACHE_DIR`; `requirements.txt` added |
| Active Cloud Compute (`runpodctl pod list`) | **PASS (`[]`)** | `0` active pods (`\$0.00/hr` ongoing burn) |
| AlphaGenome Non-Commercial Terms of Service Compliance | **PASS** | **`0` ML models trained on AlphaGenome outputs**; strict target-gene masking (`assert masked_umi_sum == 0`) on every call; no proprietary weights redistributed |
| Upstream Provenance & Redistribution Audit (`notes/DATA_PROVENANCE.md`) | **DOCUMENTED** | GEO, TCGA/cBioPortal, GATCI, PCAWG, HPA v25 (`CC BY 4.0`), UniProt (`CC BY 4.0`), Tahoe-100M (`CC0 1.0`), DepMap 26Q3 (`CC BY 4.0`) + flagged legacy CCLE/GDSC files listed for pre-public decision |
| Strict Non-Clinical & Exploratory Disclaimer Present | **PASS** | Prominent in README, Abstract, Intro, Methods, Discussion, Limitations & Collaborator Pack |
| Live-Verified Citations (PubMed PMIDs / ClinicalTrials.gov NCTs) | **PASS** | Every cited PMID (`21` refs in Paper #2) verified live via NCBI E-utilities |

---

## 2. Owner Decisions Required Before Any Public Release

### Decision A — Release Scope (Which Deliverable First?)
- [ ] **Option A1 *(Recommended First Step)* — Publish Paper #1 Independently & Keep Repo/Paper #2 Private Until Locked/Bench-Tested:**
  - **Paper #1 (`notes/PAPER1_CELLGEMMA_THYROID_BENCHMARK.pdf`):** Locked pre-registered external audit (*CellGemma 142-drug thyroid benchmark + A549 input shift + 45-line Tahoe-100M × GDSC2 2D ceiling*). Best fit: **bioRxiv (`Bioinformatics` or `Cancer Biology`)** and/or **arXiv (`q-bio.QM`)**.
  - **Paper #2 (`notes/PAPER2_HUMAN_THYROID_FOUNDATION_MODELS.pdf`) + Collaborator Pack (`notes/WETLAB_COLLABORATOR_PACK.pdf`):** Share privately with 1–3 academic thyroid oncology labs for wet-lab validation (or lock 1–2 focal claims in a fresh time-stamped pre-registration) *before* posting publicly.
- [ ] **Option A2 (Two Separate Preprints):** Post Paper #1 and Paper #2 separately, keeping Paper #2 explicitly labeled as exploratory hypothesis generation.
- [ ] **Option A3 (Keep Everything Private):** Continue working privately until prospective wet-lab data exist.

### Decision B — License Selection *(Do NOT add a `LICENSE` file until you pick!)*
| License Option | Applies To | Pros | Considerations |
|---|---|---|---|
| **MIT License** *(Recommended for code)* | Code (`scripts/`, `tests/`) | Maximum academic/community reuse; simple, 1-paragraph standard | Permissive; allows commercial reuse of *your scripts* (third-party datasets & AlphaGenome API retain their own upstream non-commercial terms!) |
| **Apache-2.0** | Code (`scripts/`, `tests/`) | Matches `google/cellgemma-e4b`'s own Apache-2.0 license + explicit patent grant | Slightly longer boilerplate |
| **CC-BY-4.0** *(Standard for bioRxiv)* | Manuscript text & figures | Standard academic preprint license; requires attribution | Compatible with virtually all journals |
| **CC-BY-NC-4.0** | Manuscript text / derived tables | Explicitly mirrors AlphaGenome's non-commercial terms | Restricts some commercial journals unless relicensed |

> **Important Upstream Attribution & Redistribution Note:** State clearly that any chosen license covers *only original code/text in this repo*, while upstream resources remain governed by their own licenses (`google/cellgemma-e4b` Apache-2.0, `AlphaGenome 2` non-commercial API terms, `DepMap Public 26Q3` CC BY 4.0, `HPA v25` CC BY 4.0, `UniProtKB` CC BY 4.0, `Tahoe-100M` CC0 1.0, `GEO`/`TCGA`/`cBioPortal`/`PCAWG` public research terms).

### Decision C — Authorship, Affiliation & AI-Assistance Transparency
- [ ] **Author Line:** `Raidh Shaaz Waleed` (confirm spelling, ORCID if desired, contact email, affiliation or `Independent Researcher, Bali, Indonesia`).
- [ ] **AI Assistance Disclosure (Required by bioRxiv / Nature / Cell / JCI):** Include a clean 2-sentence *Methods / Acknowledgments* note stating that computational scripting, statistical auditing, and manuscript drafting were performed with AI coding assistants (Claude Code & Google Antigravity/Gemini) under full human oversight, with every quantitative result programmatically reproduced and unit-tested against public datasets.
- [ ] **Conflict of Interest & Funding Statement:** Confirm `"No external funding; total cloud GPU & API spend was ~\$7.41 self-funded; the author declares no competing financial interests."`

### Decision D — Pre-Flip GitHub Checklist (Only When Ready to Make Repo Public)
- [ ] **Resolve Tracked `data/` Redistribution Audit (`notes/DATA_PROVENANCE.md`):** Decide whether to retain CC BY 4.0 `data/depmap_26q3/` with attribution and whether to omit or replace legacy `data/ccle2019/*`, `data/depmap/ChanghaoKan_Model.csv`, `data/gdsc/*`, and `data/passports/*` with download scripts.
- [ ] **Check git history before public flip:** Because earlier private commits (`< HEAD`) contained expired third-party presigned S3 URLs and Runpod account balances (now scrubbed at `HEAD`), consider either squashing/rewriting history (`git filter-repo`) or exporting a clean public release snapshot of Paper #1 before flipping visibility.
- [ ] Add chosen `LICENSE` file, verify `README.md` and `requirements.txt`, tag a clean release (`v1.0.0`), and archive on **Zenodo** for a permanent citable DOI.

