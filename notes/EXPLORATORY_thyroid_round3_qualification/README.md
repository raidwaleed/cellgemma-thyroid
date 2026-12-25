# Round 3 qualification review

**25 December 2026 · HOLD · 0 of 915 new generations · no GPU spend**

The archive labels support the proposed sample groups. The studies still lack verified exposure details, two independent baseline profiles and usable per-sample measurements. No new treatment expression values were opened. No execution record was created.

## What the archived evidence shows

The four worst drug matches among ten scored comparisons also had the greatest overlap with the genes abundant in untreated thyroid cells. This held when **any one of the 13 thyroid lines** supplied the reference list, including ten lines that had supplied none of these ten prediction prompts.

| Matched drug ranks, lower is better | Cases | Predicted decreases found in the same line’s baseline | Average overlap with 12 other baselines, range across cases |
|---|---:|---:|---:|
| 1–29 | 6 | 20.8–50.8% | 18.8–42.8% |
| 100–130 | 4 | 73.9–87.4% | 63.6–85.8% |

In 8505C, auranofin ranked 1 with 18.8% average overlap across other lines. NU7441 ranked 100 with 85.8%. Each comparison pools three archived generations. The reference lists share many genes. These are ten comparisons and 13 correlated ways of examining them. The inputs were never changed during generation.

**Candidate interpretation.** A large overlap with other thyroid lines may warn that a prediction carries little information specific to the drug. Shared gene abundance, drug class, experimental conditions and output truncation could explain the pattern. The split was discovered after viewing the ranks. It provides no validated cutoff or causal explanation. Round 2’s primary test remains **not supported** at 60/576, or p = 0.1042. The locked Round 3 secondary test asks whether larger overlap with 12 fixed external baselines predicts worse retrieval within a line. It cannot change the primary decision.

The [archived replay](checks/replay.txt) verifies the 13 old prompt hashes and the ten comparisons against the original parser. For the three historical controls, each repeat set ranked its own earlier model output 1 of 146. This is a reproducibility check. Accuracy against measured responses is a separate question. See [all ten cases](checks/archived_overlap.tsv) and the [literature review](PRIOR_ART.md).

## Dataset and chemical checks

The [66-row sample map](checks/sample_map.tsv) contains 40 GEO records and 26 raw-sequencing labels. Ten are arrays and 56 are RNA-seq samples linked to 58 runs. All 106 FASTQ files have distinct repository-reported checksums. They were neither downloaded nor independently hashed. File identity alone cannot establish that control cultures were independent.

| Study | Evidence and action before use |
|---|---|
| T1 · GSE211371 | Parental P and B arms, DMSO and BLU667 at 5 µM for 24 h. The FDA describes cis pralsetinib. PubChem CID 129073603 leaves ring stereochemistry unspecified, while CHEMBL4582651 specifies it. Verify the actual reagent. |
| T2 · GSE191148 | 10 µM Nutlin-3a for 24 h versus 0.2% DMSO. Retain the panel string. Combine runs within each of GSM5740091 and GSM5740093. Confirm independent cultures. |
| T3 · GSE49414 | 60 µM RPI-1 for 24 h. [NCATS GSRS](https://gsrs.ncats.nih.gov/ginas/app/ui/substances/LJ66VPR7DB) and PubChem agree on 3Z. The study cites synthesis. Confirm which isomer or mixture was used. Use GPL17518. |
| T4 · GSE55603 | Y15 tetrahydrochloride, 10 µM for 24 h. Keep the frozen Y15 parent. TPC1 samples use GPL10558. The paper’s TT array methods do not establish the TPC1 platform or independent cultures. Check the vehicle and replicates. |
| T5 · GSE261830 | TPC1-C01–C03 are labeled untreated, TPC1-S01–S03 are selpercatinib at 100 nM. The shared 48 h protocol appears on the control records too. Check contemporaneous harvest and vehicle. |
| T6 · PRJNA1280496 | Four TPC_NC and four TPC_GA labels. Gallic acid is named. Dose, duration, vehicle and culture independence remain unresolved. |
| CAL1 · PRJEB88458 | [Treated RNA](https://www.ebi.ac.uk/ena/browser/view/SAMEA117993208) and [control RNA](https://www.ebi.ac.uk/ena/browser/view/SAMEA117993202) confirm 48 h. The paper identifies 8.8 µM vandetanib, Thermo Fisher 464332500, versus 0.1% DMSO in triplicate. Recover count data and use each control once. |
| CAL2 · PRJNA1296796 | The paper links the accession and identifies chaetomugilin O. CAL62_20uM labels confirm concentration. RNA-specific timing, vehicle, control harvest and replicate provenance need confirmation. |
| CAL3 · PRJNA1107941 | [Archive](https://www.ebi.ac.uk/ena/browser/view/SAMN41218116) says CAL-62 and “Baicalin 50M”. [Wu et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13066978/) describe baicalein HY-N0196 with CAL62 in methods and KTC-1 in a figure caption. There is no confirmed project link. The two compounds have different structures. Do not infer units, transfer timing or replace the drug. |
| KH1 · GSE264049 | GDC-0994, Selleck S7554. Use the 1S CAS and ChEMBL evidence when resolving the supplier’s flat SMILES. GSM8209237–39 all describe KHM_5M_T1 despite distinct titles and runs. Obtain a labeled column map or process the separate runs. Do not assign by column order. |
| KH2 · GSE171473 | YK-4-279, Selleck S7679, matches the original panel. B1–B3 show 1 µM for 24 h versus C1–C3 DMSO. Verify the comparison table contains individual profiles. |
| KH3 · GSE168843 | Sigma S9133 matches disodium selenite including both sodium ions. SS5 does not prove concentration. Confirm dose, duration, PBS control timing and per-sample profiles. |

All three KHM-5M studies need independent culture and control-RNA provenance. The [structure table](checks/structures.tsv) reports chemical record comparisons. Its keys are diagnostic references and cannot be promoted to a model input manifest. The [study sources](evidence/studies.json), [product records](evidence/products.json), [sample metadata](evidence/samples.json) and [ENA file metadata](evidence/runs.json) document the evidence. One unit glyph in the CAL1 text was undecodable. The concentration units come from the paper.

## Independent baselines

- **TPC-1.** GSE346114 identifies three biological replicates, GSM10024758–60, library names sample10–12. Public analysis code suggests TPC1R1–R3. Confirm their untreated state and exact mapping against the original labeled matrix. The GEO supplement was inaccessible from this environment.
- **KHM-5M.** The [34 SRA records](evidence/khm_search.json) cover seven projects. PRJNA1182309 combines an RNA-seq label with a genomic source and tissue and donor metadata inconsistent with [CVCL_2975](https://www.cellosaurus.org/CVCL_2975). GSE307253 requires clarification of its negative controls. The new [PRJCA050808](https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA050808) lead explicitly assigns the three controls to si-NC and all six other samples to siFXYD5. Exclude it as a parental baseline. Vector controls and CAGE libraries are also unsuitable.
- **CAL-62.** Reuse the frozen baseline and panel. CAL-62 and KHM-5M each have just three proposed drugs. Losing one removes the line under the analysis lock. Any revised grid needs a documented pre-inference decision and updated quote.

## Run status

The analysis tag is `thyroid-round3-analysis-v1`, commit `a52a264801b43f8f2ac4e47444f0687fd2d73325`. All 88 entries across the four manifests match, and all 38 locked synthetic checks passed. Ten additional negative controls rejected invalid metadata and structure changes. [Preflight](checks/verification.txt) returned HOLD because the separate qualified execution record is absent.

The 305 conditions at 5 µM include three historical controls. Three draws per condition give 915 outputs, including nine control outputs and at most 12 measured drug comparisons. This grid differs from the separate dose-matched study. The earlier generation estimate was $1.54–$1.73 for 42–47 minutes, with $2.20 estimated for 60 billed minutes. The approved $2.25 ceiling includes all attempts and teardown. The estimate excludes raw sequencing analysis. Four raw-only studies alone list 121.05 GB compressed. No compute was provisioned. There is no queued job.

Five [metadata assets](checks/model_metadata.txt) match the pinned revision. Access to the tokenizer and GEO download failed with HTTP 403, the three weight files remain unverified, and authenticated Runpod access was unavailable. Confirm these, current prices and capacity before provisioning. Complete and commit the qualified baseline, chemistry, prompt, generation, bridge, reader, sample and environment records described in the locked operating guide. The archive replay cannot substitute for a new generation check. Verify preflight, generate once, pass generation QC and commit model-only overlap before opening treated measurements.

## Reproduction

In the project checkout, run from this directory using Python 3.12 with RDKit, NumPy, pandas and SciPy. In the standalone copy, use the sibling analysis checkout or pass `--repo /path/to/checkout` to the two audit scripts and set `THYROID_ARCHIVE` for the tests. Use a temporary output directory for read-only reproduction.

```sh
python3 -I -B scripts/audit.py --out /tmp/r3-metadata
python3 -I -B scripts/test_audit.py
python3 -I -B scripts/replay_archive.py --out /tmp/r3-history
```

The optional `scripts/model_assets.py` checks a local cache. Its explicit `--download` option retrieves only small metadata files by default. It cannot rent a GPU or download weight shards. The public evidence package excludes correspondence, account identifiers, model files and raw sequencing data.
