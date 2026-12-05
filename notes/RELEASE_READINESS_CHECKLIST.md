# Release, Preprint & Licensing Readiness Checklist

> **STATUS: PRIVATE — ZERO ITEMS PUBLISHED OR RELEASED.**
> Per project safety rules, the repository (`raidwaleed/cellgemma-thyroid`) remains **PRIVATE**, no `LICENSE` file has been added, and no manuscripts or posts have been submitted. Complete the owner decisions below whenever you choose to share or publish.

---

## 1. Automated Pre-Release Hygiene Audit (Verified 5 Dec 2026, ~14:40 WITA)

| Gate | Status | Evidence |
|---|---|---|
| Study #1 Frozen Checksums (`FROZEN_SHA256SUMS.txt`) | **PASS (`10/10 OK`)** | Zero pre-registered Study #1 files altered |
| Study #2 Pre-Registration Hash (`notes/STUDY2_PREREG_SHA256.txt`) | **PASS (`1/1 OK`)** | Locked before downloading `GSE193581_RAW.tar` |
| Automated CPU Unit Test Suite (`pytest`) | **PASS (`48/48`)** | Covers Studies #1, #2, #2B, #3A–3D, #4A–4B, #5 |
| Reviewer #2 Red-Team Audit (`notes/PAPER2_REDTEAM_AUDIT.md`) | **PASS** | BH-FDR verified; `GATCI` deduplicated (`n = 113`); `0` missing figures |
| Secret & Credential Leak Scan (`AIza`, `rpa_`, `treg_live_`, tokens) | **PASS (`0` leaks)** | Verified programmatically across all tests, scripts, and outputs |
| Active Cloud Compute (`runpodctl pod list`) | **PASS (`[]`)** | `0` active pods (`\$0.00/hr` ongoing burn) |
| AlphaGenome Non-Commercial Terms of Service Compliance | **PASS** | **`0` ML models trained on AlphaGenome outputs**; strict target-gene masking (`assert masked_umi_sum == 0`) on every call; no raw proprietary weights redistributed |
| Strict Non-Clinical Disclaimer Present | **PASS** | Prominent in Abstract, Intro, Discussion, Limitations & Ethics of both papers |
| Live-Verified Citations (PubMed PMIDs / ClinicalTrials.gov NCTs) | **PASS** | Every cited PMID (`21` refs in Paper #2) verified live via NCBI E-utilities |

---

## 2. Owner Decisions Required Before Any Public Release

### Decision A — Release Scope (Which Deliverable First?)
- [ ] **Option A1 (Keep Private / Collaborator-Only Sharing):** Share compiled PDFs (`notes/PAPER2_HUMAN_THYROID_FOUNDATION_MODELS.pdf` + `notes/WETLAB_COLLABORATOR_PACK.pdf`) privately with 1–3 academic thyroid oncology labs for wet-lab validation *before* public preprint (highest journal impact if wet-lab IHC/flow joins as co-authors).
- [ ] **Option A2 (Two Separate Preprints):**
  - **Paper #1 (`notes/PAPER1_CELLGEMMA_THYROID_BENCHMARK.pdf`):** Methodological negative-result + ceiling benchmark (*CellGemma 142-drug thyroid audit + 45-line Tahoe-100M × GDSC2 2D ceiling*). Best fit: **bioRxiv (`Bioinformatics` or `Cancer Biology`)** and/or **arXiv (`q-bio.QM`)**.
  - **Paper #2 (`notes/PAPER2_HUMAN_THYROID_FOUNDATION_MODELS.pdf`):** Primary human ATC multi-omics, real-patient CellGemma, unbiased surfaceome (`TPBG`/`LY6K`), 6-hospital + 2D spatial validation. Best fit: **bioRxiv (`Cancer Biology` or `Genomics`)**.
- [ ] **Option A3 (Dual-Post Both Papers Together with Public GitHub Repo).**

### Decision B — License Selection *(Do NOT add a `LICENSE` file until you pick!)*
| License Option | Applies To | Pros | Considerations |
|---|---|---|---|
| **MIT License** *(Recommended for code)* | Code (`scripts/`, `tests/`) | Maximum academic/community reuse; simple, 1-paragraph standard | Permissive; allows commercial reuse of *your scripts* (note: third-party datasets & AlphaGenome API retain their own upstream non-commercial terms!) |
| **Apache-2.0** | Code (`scripts/`, `tests/`) | Matches `google/cellgemma-e4b`'s own Apache-2.0 license + explicit patent grant | Slightly longer boilerplate |
| **CC-BY-4.0** *(Standard for bioRxiv)* | Manuscript text & figures | Standard academic preprint license; requires attribution | Compatible with virtually all journals |
| **CC-BY-NC-4.0** | Manuscript text / derived tables | Explicitly mirrors AlphaGenome's non-commercial terms | Restricts some commercial journals unless relicensed |

> **Important Upstream Attribution Note (Always Include in README if Made Public):** State clearly that your chosen license covers *only original code/text in this repo*, while upstream resources remain governed by their own licenses (`google/cellgemma-e4b` Apache-2.0, `AlphaGenome 2` non-commercial API terms, `DepMap` CC-BY-4.0, `Tahoe-100M`, `TCGA`/`cBioPortal`/`GEO`/`HPA` public data terms).

### Decision C — Authorship, Affiliation & AI-Assistance Transparency
- [ ] **Author Line:** `Raidh Shaaz Waleed` (confirm spelling, ORCID if desired, contact email, affiliation or `Independent Researcher, Bali, Indonesia`).
- [ ] **AI Assistance Disclosure (Required by bioRxiv / Nature / Cell / JCI):** Include a clean 2-sentence *Methods / Acknowledgments* note stating that computational scripting, statistical auditing, and manuscript drafting were performed with AI coding assistants (Claude Code & Google Antigravity/Gemini) under full human oversight, with every quantitative result programmatically reproduced and unit-tested against public datasets.
- [ ] **Conflict of Interest & Funding Statement:** Confirm `"No external funding; total cloud GPU & API spend was ~\$7.41 self-funded; the author declares no competing financial interests."`

### Decision D — Pre-Flip GitHub Checklist (Only When Ready to Make Repo Public)
- [ ] Scrub any personal emails/local paths if desired (verify `git log -p` has `0` secrets — already clean!).
- [ ] Add chosen `LICENSE` file and a crisp root `README.md` linking both PDFs, the interactive HTML explorer, and one-command `pytest` reproduction.
- [ ] Tag a clean release (`v1.0.0`) and archive on **Zenodo** for a permanent citable DOI to put in the bioRxiv *Code Availability* section!
